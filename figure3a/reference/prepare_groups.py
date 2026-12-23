"""Recalculate activity groups using all April captures and actual author IDs."""
import os
import csv,json,re,shutil,sys
from pathlib import Path,PurePosixPath
from tempfile import mkdtemp
from zipfile import ZipFile
import duckdb

OUT,WORK,SOURCE,APRIL=map(Path,sys.argv[1:5])
B=128
DAY_SPAN = tuple(map(int,sys.argv[4:6])) if Path(__file__).stem=="prepare_may" and len(sys.argv)==6 else tuple(map(int,sys.argv[5:7])) if Path(__file__).stem=="prepare_groups" and len(sys.argv)==7 else None
def q(p):
    return "'"+str(p).replace("\\","/").replace("'","''")+"'"

def conn():
    c=duckdb.connect()
    mem="145MB" if DAY_SPAN else "290MB"
    c.execute(f"SET threads=2; SET memory_limit='{mem}'; SET preserve_insertion_order=false; SET enable_external_file_cache=false")
    c.execute("SET partitioned_write_max_open_files=10; SET partitioned_write_flush_threshold=4096")
    c.execute(f"SET temp_directory={q(WORK/f'spill_{os.getpid()}')}")
    return c

def copy(c,sql,target,partition=None):
    fmt="FORMAT PARQUET,COMPRESSION SNAPPY,ROW_GROUP_SIZE 4096"
    if partition:
        tmp=Path(mkdtemp(dir=target.parent,prefix=target.name+"-"))
        fmt+=f",PARTITION_BY({partition})"
    else:
        tmp=target.with_suffix(".partial")
    c.execute(f"COPY ({sql}) TO {q(tmp)} ({fmt})")
    tmp.replace(target)

def scan(p):
    return f"read_parquet({q(p)},hive_partitioning=false)"

def write(path,cols,rows):
    with path.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.writer(f);w.writerow(cols);w.writerows(rows)

def main():
    for n in ("daily","post_users","activity","outcome_users","grouped_outcomes"):
        (WORK/n).mkdir(parents=True,exist_ok=True)
    archive=max(SOURCE.glob("*.zip"),key=lambda p:p.stat().st_size)
    with ZipFile(archive) as z:
        members={int(m[1]):e for e in z.infolist()
                 if (m:=re.fullmatch(r"weibo_2023-04-(\d{2})\.csv",PurePosixPath(e.filename).name))}
        assert set(members)==set(range(1,31))
        for day,e in sorted(members.items()):
            if DAY_SPAN and day not in range(*DAY_SPAN): continue
            dest=WORK/"daily"/f"{day:02}"
            if dest.exists(): continue
            raw=WORK/f"day{day:02}.csv"
            if not raw.exists():
                temp=raw.with_suffix(".extracting")
                with z.open(e) as i,temp.open("wb") as o:
                    shutil.copyfileobj(i,o,length=8*1024*1024)
                assert temp.stat().st_size==e.file_size
                temp.replace(raw)
            with raw.open(encoding="utf-8-sig",newline="") as f:
                hdr=next(csv.reader(f))
            assert {"user_id","weibo_id","is_retweet","crawler_time","crawler_time_stamp","id"}.issubset(hdr)
            columns="{"+",".join(f"'{h}':'VARCHAR'" for h in hdr)+"}"
            with conn() as c:
                c.execute("SET threads=1; SET preserve_insertion_order=true")
                base=f"""SELECT user_id uid,weibo_id wid,id selected_id,trim(is_retweet) flag,
                    try_strptime(crawler_time,'%Y-%m-%d %H:%M:%S') ct,
                    CASE WHEN regexp_full_match(crawler_time_stamp,'[0-9]{{13}}')
                    THEN try_cast(crawler_time_stamp AS BIGINT) END cms,
                    row_number() OVER () AS sr
                    FROM read_csv({q(raw)},columns={columns},header=true,delim=',',
                                  quote='"',escape='"',strict_mode=true,parallel=false)"""
                valid="""ct>=TIMESTAMP '2023-04-01' AND ct<TIMESTAMP '2023-05-01'
                         AND trim(uid)<>'' AND trim(wid)<>'' AND flag IN ('0','1')"""
                audit=c.execute(f"""SELECT count(*),count(*) FILTER(WHERE ct IS NULL),
                   count(*) FILTER(WHERE {valid}),count(*) FILTER(WHERE {valid} AND flag='0'),
                   count(*) FILTER(WHERE {valid} AND flag='1') FROM ({base})""").fetchone()
                copy(c,f"""SELECT *,{day} AS source_day,(hash(wid)%{B})::INTEGER bucket
                           FROM ({base}) WHERE {valid}""",dest,"bucket")
                write(WORK/"daily"/f"{day:02}.csv",["raw","missing_capture","retained","original","repost"],[audit])
            raw.unlink()
            print("ACTIVITY_DAY",day,audit,flush=True)
    if DAY_SPAN: return
    for k in range(B):
        dest=WORK/"post_users"/f"{k:03}"
        if dest.exists(): continue
        with conn() as c:
            x=scan(WORK/"daily"/f"??/bucket={k}/*.parquet")
            copy(c,f"""WITH u AS (SELECT wid,
                   arg_max(struct_pack(uid:=uid,flag:=flag),struct_pack(ct:=ct,cms:=coalesce(cms,-1),
                   selected_id:=coalesce(selected_id,''),source_day:=source_day,sr:=sr)) x,
                   min(uid)<>max(uid) author_conflict,min(flag)<>max(flag) flag_conflict
                   FROM {x} GROUP BY wid)
                   SELECT x.uid uid,count(*) posts,count(*) FILTER(WHERE x.flag='0') originals,
                     count(*) FILTER(WHERE author_conflict) author_conflicts,
                     count(*) FILTER(WHERE flag_conflict) flag_conflicts,
                     (hash(x.uid)%{B})::INTEGER user_bucket FROM u GROUP BY x.uid""",dest,"user_bucket")
        if k%8==7: print("ACTIVITY_DEDUP",k+1,flush=True)
    for k in range(B):
        dest=WORK/"activity"/f"{k:03}.parquet"
        if dest.exists():continue
        with conn() as c:
            x=scan(WORK/"post_users"/f"???/user_bucket={k}/*.parquet")
            copy(c,f"""SELECT uid,sum(posts)::BIGINT posts,sum(originals)::BIGINT originals,
               sum(author_conflicts)::BIGINT author_conflicts,sum(flag_conflicts)::BIGINT flag_conflicts
               FROM {x} GROUP BY uid""",dest)
    for k in range(64):
        dest=WORK/"outcome_users"/f"{k:02}"
        if dest.exists(): continue
        with conn() as c:
            x=scan(APRIL/"analysis/work/latest"/f"bucket_{k:02}.parquet")
            copy(c,f"""SELECT user_id uid,r_weibo_id oid,n_zhan z,n_r_zhan h,
                   (hash(user_id)%{B})::INTEGER user_bucket FROM {x}
                   WHERE age_s>=0 AND delay_s>=0 AND n_zhan>=0 AND n_r_zhan>=0
                   AND n_r_zhan<2097152 AND trim(user_id)<>'' AND trim(r_weibo_id)<>''""",dest,"user_bucket")
    for k in range(B):
        dest=WORK/"grouped_outcomes"/f"{k:03}"
        if dest.exists(): continue
        with conn() as c:
            a=scan(WORK/"activity"/f"{k:03}.parquet")
            x=scan(WORK/"outcome_users"/f"??/user_bucket={k}/*.parquet")
            copy(c,f"""SELECT x.uid,oid,z,CASE WHEN h=0 THEN -1 ELSE floor(log2(h))::INTEGER END bin,
                    coalesce(a.posts,0) posts,(hash(oid)%{B})::INTEGER oid_bucket
                    FROM {x} x LEFT JOIN {a} a USING(uid)""",dest,"oid_bucket")
        if k%8==7: print("OUTCOME_LINK",k+1,flush=True)
    print("FIGURE3_INPUT_COMPLETE",flush=True)

if __name__=="__main__":
    main()

