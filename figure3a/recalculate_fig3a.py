"""Aggregate Figure 3(a) from the complete April user-activity ledger.
No user/post identifiers are written. Checkpoints contain aggregate counts only.
Requires DuckDB; all large queries operate one existing hash partition at a time.
"""
import argparse,csv,json,math,hashlib,sys,zipfile,xml.etree.ElementTree as ET,shutil
from pathlib import Path
import duckdb
DEFAULT_WORK=Path('C:/Users/Administrator/Documents/Codex/2026-11-04/d-weibo-data1/.figure3_groups_scratch')
DEFAULT_REF=Path('D:/weibo_april_filtered/figure3_user_groups_2026-11-10')
DEFAULT_DOC=Path('C:/Users/Administrator/Documents/Codex/2026-11-10/zhe/outputs/Supplementary_Materials_Reordered_GitHub.docx')
EDGES=[1,2,3,4,8,16,32,64,128,256,512,1024,2048,4096,8192]
GROUPS=['low','middle','high']
def lit(x):return "'"+str(x).replace('\\','/').replace("'","''")+"'"
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def group(col):return f'CASE WHEN {col}<4 THEN 0 WHEN {col}<64 THEN 1 ELSE 2 END'
def main(a):
 out=a.out;out.mkdir(parents=True,exist_ok=True);cache=out/'checkpoints';cache.mkdir(exist_ok=True)
 files=sorted((a.work/'activity').glob('???.parquet'))
 assert len(files)==128
 assert len(list((a.work/'daily').glob('??.csv')))==30
 c=duckdb.connect();c.execute("SET threads=2; SET memory_limit='256MB'; SET preserve_insertion_order=false")
 c.execute('SET temp_directory='+lit(out/'spill'))
 cases='CASE '+ ' '.join(f'WHEN posts<{edge} THEN {i}' for i,edge in enumerate(EDGES[1:]))+f' ELSE {len(EDGES)-1} END'
 input_stamp=[(p.name,p.stat().st_size,p.stat().st_mtime_ns) for p in files]
 stamp=json.dumps(dict(activity=input_stamp,bin_edges=EDGES,work=str(a.work),schema_version=1))
 stampfile=out/'input_stamp.json'
 if stampfile.exists():assert json.loads(stampfile.read_text())==json.loads(stamp),'Input or binning changed; use a new output directory.'
 else:stampfile.write_text(stamp,encoding='utf8')
 bins={};totals={};overlap={};quality=[0]*9
 for k,p in enumerate(files):
  checkpoint=cache/f'{k:03}.json'
  if not checkpoint.exists():
   ac=f'read_parquet({lit(p)})'
   # uid uniqueness is checked locally; hash bucket disjointness ensures global uniqueness.
   q=c.execute(f'''SELECT count(*),count(DISTINCT uid),sum(posts),sum(originals),
    sum(author_conflicts),sum(flag_conflicts),count(*) FILTER(WHERE uid IS NULL OR trim(uid)=''),
    count(*) FILTER(WHERE posts<1 OR originals<0 OR originals>posts OR posts IS NULL OR originals IS NULL),
    count(*) FILTER(WHERE hash(uid)%128<>{k}) FROM {ac}''').fetchone()
   bs=c.execute(f'''SELECT {cases} bin,count(*),sum(posts),sum(originals),
     sum(originals::DOUBLE/posts),min(posts),max(posts) FROM {ac} GROUP BY 1 ORDER BY 1''').fetchall()
   gs=c.execute(f'''SELECT {group('posts')} g,count(*),sum(posts),sum(originals),sum(originals::DOUBLE/posts)
     FROM {ac} GROUP BY 1 ORDER BY 1''').fetchall()
   outcomes=a.work/'grouped_outcomes'/f'{k:03}'/'oid_bucket=*'/'*.parquet'
   # Group all Figure 3(b) eligible reposts by actual author, then compare to the full ledger.
   ov=c.execute(f'''WITH o AS (SELECT uid,min(posts) old_min_posts,max(posts) old_max_posts,
     count(*) n,sum(CASE WHEN bin BETWEEN -1 AND 17 THEN 1 ELSE 0 END) support_n
     FROM read_parquet({lit(outcomes)},hive_partitioning=false) GROUP BY uid)
     SELECT CASE WHEN ac.uid IS NULL THEN -1 ELSE {group('ac.posts')} END g,
     count(*),sum(o.n),count(*) FILTER(WHERE support_n>0),sum(support_n),
     count(*) FILTER(WHERE ac.uid IS NULL),
     count(*) FILTER(WHERE old_min_posts<>ac.posts OR old_max_posts<>ac.posts),
     count(*) FILTER(WHERE ({group('old_min_posts')})<>({group('ac.posts')}) OR ({group('old_max_posts')})<>({group('ac.posts')}))
     FROM o LEFT JOIN {ac} ac USING(uid) GROUP BY 1 ORDER BY 1''').fetchall()
   checkpoint.write_text(json.dumps(dict(quality=q,bins=bs,groups=gs,overlap=ov)),encoding='utf8')
  z=json.loads(checkpoint.read_text());quality=[x+y for x,y in zip(quality,z['quality'])]
  for b,n,pst,org,srat,mi,ma in z['bins']:
   v=bins.setdefault(b,[0,0,0,0.,None,None]);v[:4]=[x+y for x,y in zip(v[:4],[n,pst,org,srat])]
   v[4]=mi if v[4] is None else min(v[4],mi);v[5]=ma if v[5] is None else max(v[5],ma)
  for g,*nums in z['groups']:
   v=totals.setdefault(g,[0,0,0,0.]);totals[g]=[x+y for x,y in zip(v,nums)]
  for g,*nums in z['overlap']:
   v=overlap.setdefault(g,[0]*7);overlap[g]=[x+y for x,y in zip(v,nums)]
  if k%16==15:print('ACTIVITY_AND_GROUP_LINK_VERIFIED',k+1,flush=True)
 assert quality[0]==quality[1] and quality[6:]==[0,0,0],quality
 previous={r['group']:r for r in read(a.reference/'group_totals.csv') if r['scenario']=='baseline'}
 assert -1 not in overlap,'There are unmatched eligible authors'
 rows=[]
 for i in range(len(EDGES)):
  lo=EDGES[i];hi=EDGES[i+1] if i+1<len(EDGES) else None;g=0 if lo<4 else 1 if lo<64 else 2
  n,pst,org,srat,mi,ma=bins.get(i,[0,0,0,0.,None,None])
  assert hi is None or not any(lo<t<hi for t in (4,64))
  rows.append(dict(bin_index=i,posts_lower_inclusive=lo,posts_upper_exclusive=hi,
   posts_label=str(lo) if hi==lo+1 else f'{lo}–{hi-1}' if hi else f'{lo}+',group=GROUPS[g],
   users=n,unique_posts=pst,unique_original_posts=org,sum_user_originality=srat,
   mean_user_originality=srat/n if n else None,pooled_post_originality_not_plotted=org/pst if pst else None,
   actual_posts_min=mi,actual_posts_max=ma))
 save(out/'figure3a_bins.csv',rows)
 group_rows=[]
 for g,name in enumerate(GROUPS):
  n,pst,org,srat=totals[g];v=overlap[g];ref=previous[name]
  assert n==int(ref['users']) and pst==int(ref['unique_posts']) and org==int(ref['unique_original_posts'])
  assert math.isclose(srat/n,float(ref['mean_user_originality']),abs_tol=1e-12)
  assert v[2]==int(ref['users_in_common_support']) and v[3]==int(ref['reposts_in_common_support'])
  assert v[4:]==[0,0,0],v
  group_rows.append(dict(group=name,all_activity_users=n,unique_posts=pst,unique_original_posts=org,
   mean_user_originality=srat/n,eligible_repost_users=v[0],eligible_reposts=v[1],
   common_support_repost_users=v[2],common_support_reposts=v[3],
   users_outside_eligible_repost_sample=n-v[0],users_outside_common_support=n-v[2],
   shared_users_unmatched=v[4],shared_users_post_count_mismatches=v[5],shared_users_group_mismatches=v[6],
   previous_group_totals_users=int(ref['users']),previous_group_totals_support_users=int(ref['users_in_common_support'])))
 save(out/'group_reconciliation.csv',group_rows)
 assert sum(r['users'] for r in rows)==quality[0]==28632884
 assert sum(r['unique_posts'] for r in rows)==quality[2]==571334673
 assert sum(r['unique_original_posts'] for r in rows)==quality[3]==243197927
 assert sum(r['eligible_reposts'] for r in group_rows)==315992251
 # Parse Appendix C table cells rather than relying on text counts in a README.
 ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
 doc=ET.fromstring(zipfile.ZipFile(a.appendix).read('word/document.xml'))
 paras=[''.join(t.text or '' for t in p.findall('.//w:t',ns)) for p in doc.findall('.//w:p',ns)]
 start=next(i for i,s in enumerate(paras) if s.startswith('Appendix C'))
 end=next(i for i in range(start+1,len(paras)) if paras[i].startswith('Appendix D'))
 (out/'appendix_C_reference_excerpt.txt').write_text('\n'.join(paras[start:end]),encoding='utf8')
 tablerows=[]
 for tr in doc.findall('.//w:tbl/w:tr',ns):
  values=[''.join(t.text or '' for t in tc.findall('.//w:t',ns)) for tc in tr.findall('w:tc',ns)]
  if len(values)==6 and values[0].replace(' ','')=='(4,64)':tablerows.append(values)
 assert len(tablerows)==3,tablerows
 appendix_check=[]
 for r,tr in zip(group_rows,tablerows):
  counts=[int(v.replace(',','')) for v in tr[2:]]
  assert counts[0]==r['all_activity_users'] and counts[1]==r['common_support_repost_users'] and counts[2]==r['common_support_reposts']
  ref=previous[r['group']];assert counts[3]==int(ref['unique_originals_in_common_support'])
  appendix_check.append(dict(group=r['group'],appendix_C_all_users=counts[0],appendix_C_users_in_support=counts[1],appendix_C_reposts_in_support=counts[2],appendix_C_originals_in_support=counts[3],all_checked_counts_match=True))
 save(out/'appendix_C_reconciliation.csv',appendix_check)
 audit=dict(all_activity_users=quality[0],distinct_observed_posts=quality[2],distinct_original_posts=quality[3],distinct_reposts=quality[2]-quality[3],
  author_conflict_posts=quality[4],flag_conflict_posts=quality[5],invalid_user_rows=quality[6],invalid_count_rows=quality[7],wrong_hash_partition_rows=quality[8],
  eligible_repost_users=sum(r['eligible_repost_users'] for r in group_rows),common_support_users=sum(r['common_support_repost_users'] for r in group_rows),
  eligible_reposts=315992251,common_support_reposts=sum(r['common_support_reposts'] for r in group_rows),
  mismatch_users=0,appendix_C_verified=True,full_activity_ledger_reused=True,duckdb_version=duckdb.__version__)
 (out/'checks.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
 originals=[a.reference/'prepare_groups.py',a.reference/'estimate_groups.py',a.reference/'group_totals.csv',a.reference/'group_curves.csv',a.reference/'sample_audit.json',a.reference/'activity_daily_flow.csv',a.appendix]
 provenance=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size) for p in originals]
 save(out/'source_provenance.csv',provenance)
 refout=out/'reference';refout.mkdir(exist_ok=True)
 for p in originals:
  if p.suffix!='.docx':shutil.copy2(p,refout/p.name)
 print(json.dumps(audit,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=DEFAULT_WORK);p.add_argument('--reference',type=Path,default=DEFAULT_REF);p.add_argument('--appendix',type=Path,default=DEFAULT_DOC);p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);main(p.parse_args())
