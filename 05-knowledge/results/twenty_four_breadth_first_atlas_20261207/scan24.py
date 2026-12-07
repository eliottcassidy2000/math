#!/usr/bin/env python3
"""Snapshot positions, commit messages, and a breadth-first Markdown trace.
python scan24.py SNAPSHOT_REPO FULL_HISTORY_REPO REV OUTPUT [EXISTING_RAW_GREP]
The latter is optional. For documented grep semantics use git with PCRE2.
"""
import csv, re, os, sys, json, subprocess, posixpath, collections, urllib.parse, pathlib
repo,hist,rev,out=sys.argv[1:5]
out=pathlib.Path(out); out.mkdir(parents=True,exist_ok=True)
def git(where,*argv):
 return subprocess.check_output(['git','-C',where,*argv])
rev=git(repo,'rev-parse',rev).decode().strip()
needle=r'(?<![[:alnum:]_])(?:24|twenty[- ]four)(?![[:alnum:]_])'
if len(sys.argv)>5:
 raw=pathlib.Path(sys.argv[5]).read_bytes()
else:
 p=subprocess.run(['git','-C',repo,'-c','core.quotePath=false','grep','-I','-z','-n','--column','-o','-i','-P',needle,rev,'--'],stdout=subprocess.PIPE,check=False)
 if p.returncode not in (0,1):raise RuntimeError(f'git grep failed: {p.returncode}')
 raw=p.stdout
tree={}
for b in git(repo,'ls-tree','-r','-z',rev).split(b'\0'):
 if not b:continue
 m,p=b.split(b'\t',1); mode,typ,sha=m.decode().split()
 if typ=='blob':tree[p.decode('utf-8','replace')]=sha
pat=re.compile(rb'(.*?)\0([0-9]+)\0([0-9]+)\0(24|twenty[- ]four)\n',re.I|re.S)
counts=collections.Counter(); lines=pathset=0; files=set(); last=None; end=0
with (out/'positions.tsv').open('w',newline='',encoding='utf8') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['path','line','byte_column','token'])
 for m in pat.finditer(raw):
  if m.start()!=end:raise ValueError(f'unparsed grep output at {end}')
  end=m.end(); a,l,c,t=[x.decode('utf8','replace') for x in m.groups()]; a=a.split(':',1)[1]
  w.writerow([a,l,c,t]);files.add(a);counts[a.split('/')[0] if '/' in a else '(top level)']+=1
  if (a,l)!=last:lines+=1;last=(a,l)
if end!=len(raw):raise ValueError('unparsed grep tail')
del raw
byfile=collections.Counter(p.split('/')[0] if '/' in p else '(top level)' for p in files)
hist_raw=git(hist,'log','--format=%H%x00%as%x00%B%x00',rev).decode('utf8','replace').split('\0')
commit_rows=[];n_commits=(len(hist_raw)-1)//3
literal=re.compile(r'(?<![\w])(?:24|twenty[- ]four)(?![\w])',re.I)
for a,d,b in zip(hist_raw[0::3],hist_raw[1::3],hist_raw[2::3]):
 if not re.search(r'^[0-9a-f]{40}$',a.strip()):raise ValueError('invalid git log record')
 if (m:=len(literal.findall(b))):commit_rows.append((a.strip(),d,m,b.splitlines()[0] if b.splitlines() else ''))
with (out/'commit-matches.tsv').open('w',newline='',encoding='utf8') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['commit','author_date','hits_in_subject_and_body','subject']);w.writerows(commit_rows)
name_hits=[p for p in tree if re.search(r'(?<![A-Za-z0-9])24(?![A-Za-z0-9])|twenty[-_ ]four',p,re.I)]
(out/'filename-matches.txt').write_text(''.join(json.dumps(p,ensure_ascii=False)+'\n' for p in sorted(name_hits)))
md={p for p in tree if p.endswith(('.md','.txt')) and p.startswith(('01-canon/','05-knowledge/','07-reflections/','06-writeups/'))}
seed_rx=re.compile(r'THM-(484|481|990|2445|3378|3487|3645|4251|4752|4759|4760|5254|5255)-|marked_24_13_descent_wheel.*ARCHIVE|24-WINDOW|chanpak_mod24_moonshine_ports.*README|prime24_boundary.*README|odlyzko24.*README|pisano_figurate_golay_24.*README|torsion_24_prime_graphs.*README|monster_24_pairing.*PAIRED|tournament_24bit_overlap.*README|triangular_29_16_prime_transport24.*README|lattices_modular_repunits_20261021|monster_levels_square_sum_7_21_20261022|procgen_seven_20260926_seven_n_plus_one|two-exceptional-pairs-12-24|dehn_corner_packing_leech_zero_sections.*README|golay_quintic_octad_moore_leakage.*README|prescribed_prime_30000.*OCTADS|ramanujan_decimal_pell_trace.*README|chanpak_downward_cap_phase_242526.*README|fresh_unit_prime_gluing.*README|square_sum_345_leech_divisor_balance.*README|six_sheet_tournament_cubes.*README|two_three_wheels_synthesis.*WHEELS|unit_shields_wheel_followup.*WHEEL_FOLLOWUP|fibonacci-farey-q15-four-state-and-mod6-24-state-bridge',re.I)
seeds=sorted(p for p in md if seed_rx.search(p) and not any('/'+s+'/' in p for s in ['sources','inputs','audit','review','remote_fetched']))
siblings=collections.defaultdict(list)
for p in md:siblings[posixpath.dirname(p)].append(p)
target_rx=re.compile(r'\]\(\s*(?:<([^>]+)>|([^\s()]+))')
canon_id={pathlib.PurePosixPath(p).name.split('-',2)[:2][0]+'-'+pathlib.PurePosixPath(p).name.split('-',2)[:2][1]:p for p in sorted(md) if re.match(r'^01-canon/theorems/(?:THM|LEM)-\d+-',p)}
def contextual(path,source):
 path=path.split('#',1)[0].split('?',1)[0]
 if not path:return None
 if path.startswith('https://github.com/eliottcassidy2000/math/blob/'):
  path=path.split('/',7)[-1]; d=urllib.parse.unquote(path)
 elif re.match(r'\w+:',path):return None
 else:d=posixpath.normpath(posixpath.join(posixpath.dirname(source),urllib.parse.unquote(path)))
 if d in md:return d
 if d+'/README.md' in md:return d+'/README.md'
 return None
seen=dict.fromkeys(seeds,0);why={};q=collections.deque(seeds)
while q:
 p=q.popleft(); depth=seen[p]
 if depth>=3:continue
 src=git(repo,'show',rev+':'+p).decode('utf8','replace')
 nbr={d:'relative or repository link' for x in target_rx.findall(src) if (d:=contextual(x[0] or x[1],p))}
 for k in set(re.findall(r'\b(?:THM|LEM)-\d+\b',src)):
  if k in canon_id:nbr.setdefault(canon_id[k],'theorem reference')
 parent=posixpath.dirname(p)
 if parent.startswith('05-knowledge/results/') and len(siblings[parent])<=35:
  for d in siblings[parent]:nbr.setdefault(d,'same research packet')
 for d,why_d in sorted(nbr.items()):
  if d in seen or pathlib.PurePosixPath(d).name in {'INDEX.md','CURRENT-FRONTIER.md','MISTAKES-LOG.md'}:continue
  seen[d]=depth+1;why[d]=(p,why_d);q.append(d)
with (out/'breadth-first.tsv').open('w',newline='',encoding='utf8') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['depth','source_document','via','mechanism','contains_literal_24'])
 for p,k in seen.items():
  parent,method=why.get(p,('','search seed'))
  w.writerow([k,p,parent,method,int(p in files)])
summary=dict(revision=rev,tracked_blobs=len(tree),matching_text_paths=len(files),matching_distinct_blobs=len({tree[p] for p in files if p in tree}),matching_lines=lines,occurrences=sum(counts.values()),literal_pathnames=len(name_hits),reachable_commits=n_commits,matching_commits=len(commit_rows),by_folder={p:[byfile[p],n] for p,n in counts.most_common()},depth_histogram=dict(collections.Counter(seen.values())),seeds=seeds)
(out/'coverage.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
