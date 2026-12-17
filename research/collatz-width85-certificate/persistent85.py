from pathlib import Path
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from collections import deque
import subprocess, sys, time, os

root=Path('shards'); words=Path('words').read_text().split(); priority=Path('priority').read_text().split()
orig=Path('resume85.cpp').read_text()
src=r'''
  build();
  string mark;
  while(cin>>chosen>>mark){
   resume=mark!="-"; after=0;
   if(resume)for(char p:mark){if(p<'0'||p>'9')abort();after=10*after+(p-'0');}
   string stem=string(argv[3])+"/"+chosen;
   nheight=ndyad=nmask=remain=0;
   ofstream out(stem+".batch",ios::binary|ios::trunc);
   if(!out)abort();
   streambuf* old=cout.rdbuf(out.rdbuf());
   dfs(1,0,-2*d,0);
   cout.flush(); cout.rdbuf(old);
   out.close();
   if(!out||rename((stem+".batch").c_str(),(stem+".batchdone").c_str()))abort();
   cerr<<chosen<<" "<<remain<<"\n";
  }
'''
old='  build();dfs(1,0,-2*d,0);\n  cerr<<"L="<<L<<" j="<<j<<" height="<<nheight<<" suffix="<<nmask<<" dyad="<<ndyad<<" reduced="<<remain<<"\\n";'
assert orig.count(old)==1
patched=orig.replace(old,src).replace('if(argc>3)chosen=argv[3];','if(argc!=4)abort();')
Path('batch85.cpp').write_text(patched)
subprocess.run(['g++','-O3','-std=c++17','batch85.cpp','-o','batch85'],check=True)

def rows(p,complete=False):
 if not p.exists():return []
 x=p.read_bytes().splitlines(keepends=True)
 if complete:assert all(t.endswith(b'\n') for t in x)
 return [t for t in x if t.endswith(b'\n')]
def keys(w,X):
 V=[r.split() for r in X]
 assert all(len(r)==7 and r[:2]==[b'4',b'85'] for r in V)
 K=[int(r[-1]) for r in V]
 assert all(a<b for a,b in zip(K,K[1:])) and all(f'{k:085b}'.startswith(w) for k in K)
 return K
def glue(w,A,B):
 Ka,Kb=keys(w,A),keys(w,B)
 if Ka and Kb and Kb[0]<=Ka[-1]:
  j=bisect_left(Ka,Kb[0]); n=min(len(A)-j,len(B)); assert A[j:j+n]==B[:n],w
  B=B[n:]
 X=A+B;keys(w,X);return X
def prepare(w):
 files=[root/(w+e) for e in ('.partial','.suffix','.batch','.batchdone')]
 X=[]
 for p in files:X=glue(w,X,rows(p,complete=p.suffix=='.batchdone'))
 K=keys(w,X)
 if files[-1].is_file():
  temp=root/(w+'.batch-finish');temp.write_bytes(b''.join(X));temp.replace(root/(w+'.tsv'))
 else:
  temp=root/(w+'.batch-checkpoint');temp.write_bytes(b''.join(X));temp.replace(files[0])
 for p in files[1:]:p.unlink(missing_ok=True)
 return None if (root/(w+'.tsv')).exists() else (w,str(K[-1]) if K else '-')
def final(w):
 p=root/(w+'.batchdone');assert p.is_file()
 X=glue(w,rows(root/(w+'.partial')),rows(p,complete=True))
 temp=root/(w+'.batch-finish');temp.write_bytes(b''.join(X));temp.replace(root/(w+'.tsv'))
 p.unlink()
 if (root/(w+'.partial')).exists():(root/(w+'.partial')).unlink()

if len(sys.argv)>1:
 d=Path('batch-test');d.mkdir(exist_ok=True)
 small=sorted((p for p in root.glob('*.tsv') if p.stat().st_size>0),key=lambda p:p.stat().st_size)[:6]
 cases=[]
 for i,p in enumerate(small):
  K=keys(p.stem,rows(p,True)); mark=str(K[len(K)//2]) if i%2 and len(K)>1 else '-'
  cases.append((p,mark))
 a=''.join(f'{p.stem} {m}\n' for p,m in cases)
 subprocess.run(['./batch85','85','85',str(d)],input=a,text=True,check=True)
 for p,m in cases:
  f=rows(p,True); k=keys(p.stem,f)
  out=rows(d/(p.stem+'.batchdone'),True);keys(p.stem,out)
  assert out==[x for x,v in zip(f,k) if m=='-' or v>int(m)]
 print('batch words and resumed tails match',len(cases),flush=True)
 sys.exit(0)

todo=[prepare(w) for w in priority if not (root/(w+'.tsv')).exists()];todo=[x for x in todo if x]
print('pending',len(todo),flush=True)
handles=[]
for i in range(min(8,len(todo))):
 part=todo[i::8]; p=Path(f'batch-tasks-{i}.txt')
 p.write_text(''.join(f'{w} {m}\n' for w,m in part))
 f=p.open('r'); log=Path(f'batch-log-{i}.txt').open('w')
 proc=subprocess.Popen(['./batch85','85','85',str(root)],stdin=f,stderr=log)
 handles.append([proc,deque(w for w,_ in part),f,log])
while handles:
 for v in handles[:]:
  proc,W,f,l=v
  while W and (root/(W[0]+'.batchdone')).is_file():final(W.popleft())
  k=proc.poll()
  if k is not None:
   while W and (root/(W[0]+".batchdone")).is_file():final(W.popleft())
   assert k==0 and not W,(k,list(W)[:3])
   handles.remove(v);f.close();l.close()
 print('completed',sum((root/(w+'.tsv')).exists() for w in words),flush=True)
 if handles:time.sleep(3)
with open('sharded-85.tsv','wb') as out:
 for w in words:out.write((root/(w+'.tsv')).read_bytes())
