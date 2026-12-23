"""Original-post clustered comparison of April user activity groups."""
import csv,json,math,sys
from pathlib import Path
from itertools import product,combinations
from collections import defaultdict

OUT,WORK=map(Path,sys.argv[1:3])
sys.path.insert(0,str(OUT))
# prepare_groups uses its four positional arguments to initialize paths.
sys.argv=[sys.argv[0],str(OUT),str(WORK),"D:/weibo_data1","D:/weibo_april_filtered"]
from prepare_groups import conn,scan,write
from statistics import NormalDist

SCENARIOS={"baseline":(4,64),"lower_thresholds":(3,56),"higher_thresholds":(5,72)}
LABELS=("low","middle","high")
Q=NormalDist().inv_cdf(.975)

def category(lo,hi):
    return f"CASE WHEN posts<{lo} THEN 0 WHEN posts<{hi} THEN 1 ELSE 2 END"

def data(k):
    return scan(WORK/"grouped_outcomes"/f"???/oid_bucket={k}/*.parquet")

def fetch(c,query):
    return c.execute(query).fetchall()

def sum_stats(x,y):
    return [a+b for a,b in zip(x,y)]

def width(n):
    return (0,1) if n==-1 else (2**n,2**(n+1))

def passed(n,g,ss,top):
    return n>=10000 and g>=100 and n*n/ss>=30 and top/n<=.20

def aggregate():
    work=WORK/"curve_parts"
    work.mkdir(exist_ok=True)
    names=list(SCENARIOS)
    results={}
    for name,(low,high) in SCENARIOS.items():
        total={}
        kind=category(low,high)
        for k in range(128):
            cache=work/f"{name}_{k:03}.json"
            if not cache.exists():
                wide=",".join(f"count(*) FILTER(WHERE g={i})::DOUBLE n{i},coalesce(sum(z) FILTER(WHERE g={i}),0)::DOUBLE s{i}" for i in range(3))
                grp=[f"sum(n{i}), count(*) FILTER(WHERE n{i}>0),sum(n{i}*n{i}),max(n{i}),sum(s{i}),max(s{i})" for i in range(3)]
                cross=[f"sum({a}{i}*{b}{j})" for i,j in product(range(3),repeat=2) for a,b in (("n","n"),("s","n"),("s","s"))]
                with conn() as c:
                    rows=fetch(c,f"""WITH x AS (SELECT oid,bin,z,{kind} g FROM {data(k)} WHERE posts>0),
                    w AS (SELECT oid,bin,{wide} FROM x GROUP BY oid,bin)
                    SELECT bin,count(*),{','.join(grp+cross)} FROM w GROUP BY bin""")
                t=cache.with_suffix(".tmp")
                t.write_text(json.dumps(rows),encoding="utf-8")
                t.replace(cache)
            for kbin,*row in json.loads(cache.read_text(encoding="utf-8")):
                if kbin not in total:
                    total[kbin]=row
                else:
                    maxima={4,6,10,12,16,18}
                    total[kbin]=[max(a,b) if i in maxima else a+b for i,(a,b) in enumerate(zip(total[kbin],row))]
            if k%16==15:print("FIGURE3_CURVE",name,k+1,flush=True)
        results[name]=total
    return results

def support_domain(results):
    use=[]
    for b in range(-1,21):
        if all(b in table and all(passed(*table[b][1+6*i:5+6*i]) for i in range(3))
               for table in results.values()):
            use.append(b)
        else:
            break
    if not use:
        raise RuntimeError("No continuous common support from zero.")
    return use

def report(results,domain):
    group_rows=[]
    compare=[]
    for name,table in results.items():
        for b,row in sorted(table.items()):
            grand=int(row[0])
            summary=[row[1+6*i:7+6*i] for i in range(3)]
            mu=[s[4]/s[0] if s[0] else None for s in summary]
            def covariance(i,j):
                at=lambda i,j: row[19+3*(i*3+j):22+3*(i*3+j)]
                nn,sn,ss=at(i,j)
                ns=at(j,i)[1]
                return grand/(grand-1)*(ss-mu[i]*ns-mu[j]*sn+mu[i]*mu[j]*nn)/(summary[i][0]*summary[j][0])
            for i,(n,g,ss,top,z,tz) in enumerate(summary):
                se=math.sqrt(max(0,covariance(i,i))) if b in domain else None
                group_rows.append((name,LABELS[i],b,*width(b),int(n),int(g),n*n/ss if ss else None,
                    top/n if n else None,tz/z if z else None,int(z),mu[i] if b in domain else None,
                    mu[i]-Q*se if b in domain else None,mu[i]+Q*se if b in domain else None,b in domain))
            if b in domain:
                for i,j in combinations(range(3),2):
                    effect=mu[j]-mu[i]
                    se=math.sqrt(max(0,covariance(i,i)+covariance(j,j)-2*covariance(i,j)))
                    compare.append((name,LABELS[j],LABELS[i],b,*width(b),effect,effect-Q*se,effect+Q*se,grand))
    write(OUT/"group_curves.csv",["scenario","group","k","heat_lo","heat_hi_exclusive","reposts","unique_originals",
        "effective_originals","top_record_share","top_likes_share","likes_sum","mean_likes","cluster95_low","cluster95_high",
        "in_common_support"],group_rows)
    write(OUT/"group_contrasts.csv",["scenario","group","reference","k","heat_lo","heat_hi_exclusive","mean_difference",
        "cluster95_low","cluster95_high","pooled_original_clusters"],compare)
    with conn() as c:
        ac=scan(WORK/"activity"/"???.parquet")
        gr=scan(WORK/"grouped_outcomes"/"???/oid_bucket=*/*.parquet")
        act=fetch(c,f"SELECT sum(posts),sum(originals),sum(author_conflicts),sum(flag_conflicts),count(*) FROM {ac}")[0]
        nomatch=fetch(c,f"SELECT count(*) FILTER(WHERE posts=0), count(*) FROM {gr}")[0]
        counts=[]
        for name,(lo,hi) in SCENARIOS.items():
            cat=category(lo,hi)
            a=fetch(c,f"""SELECT {cat} AS g,count(*),sum(posts),sum(originals),avg(originals::DOUBLE/posts)
                           FROM {ac} GROUP BY 1 ORDER BY 1""")
            # The private outcomes are laid out by user hash, so each user is counted in one directory.
            users=defaultdict(int)
            for k in range(128):
                u=scan(WORK/"grouped_outcomes"/f"{k:03}/oid_bucket=*/*.parquet")
                for key,n in fetch(c,f"""SELECT {cat} AS g,count(DISTINCT uid) FROM {u}
                    WHERE posts>0 AND bin BETWEEN {domain[0]} AND {domain[-1]} GROUP BY 1"""):
                    users[key]+=n
            originals=defaultdict(int)
            reposts=defaultdict(int)
            for k in range(128):
                for key,n,g in fetch(c,f"""SELECT {cat} AS g,count(*),count(DISTINCT oid) FROM {data(k)}
                    WHERE posts>0 AND bin BETWEEN {domain[0]} AND {domain[-1]} GROUP BY 1"""):
                    originals[key]+=g
                    reposts[key]+=n
            for g,n,p,o,ratio in a:
                counts.append((name,lo,hi,LABELS[g],n,p,o,ratio,users[g],reposts[g],originals[g]))
    write(OUT/"group_totals.csv",["scenario","low_threshold","high_threshold","group","users","unique_posts",
         "unique_original_posts","mean_user_originality","users_in_common_support","reposts_in_common_support",
         "unique_originals_in_common_support"],counts)
    (OUT/"sample_audit.json").write_text(json.dumps(dict(unique_posts=act[0],unique_original_posts=act[1],
         conflicting_author_posts=act[2],conflicting_flag_posts=act[3],authors=act[4],
         unmatched_repost_user_rows=nomatch[0],repost_rows_with_nonempty_user=nomatch[1],
         common_bins=domain),indent=2),encoding="utf-8")
    plot(group_rows,domain)
    print("FIGURE3_COMPLETE",domain,counts,flush=True)

def plot(rows,domain):
    import os
    os.environ["OPENBLAS_NUM_THREADS"]="1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(13,4.3),sharey=True,layout="constrained")
    for ax,name in zip(axes,SCENARIOS):
        for group in LABELS:
            r=[v for v in rows if v[0]==name and v[1]==group and v[-1]]
            ax.plot([v[2] for v in r],[v[11] for v in r],marker=".",label=group)
            ax.fill_between([v[2] for v in r],[v[12] for v in r],[v[13] for v in r],alpha=.13)
        ax.set(title=f"{name} ({SCENARIOS[name][0]}, {SCENARIOS[name][1]})",xlabel="Original-like bin k (−1 = zero)")
        ax.grid(alpha=.2)
    axes[0].set_ylabel("Mean repost likes per repost")
    axes[0].legend()
    fig.savefig(OUT/"figure3_recalculation.png",dpi=210)
    plt.close(fig)

if __name__=="__main__":
    report((r:=aggregate()),support_domain(r))

