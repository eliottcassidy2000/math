"""Build a page/number concordance and trace it across a pinned git history.
Usage: python inventory.py eleven-squares.pdf git-directory output-directory [ref]
The git directory needs the relevant blobs present, or an ordinary full clone.
Only source-derived tokens, not PDF text, are stored in the output.
"""
import collections as C
import re, subprocess as S, sys
from pathlib import Path

pdf, repo, dest, *refs = sys.argv[1:]
dest=Path(dest)
def git(*args):
    return S.check_output(["git","-C",repo,*args])
ref=git("rev-parse",refs[0] if refs else "HEAD").decode().strip()
raw=S.check_output(["pdftotext","-layout",pdf,"-"]).decode()
pages=raw.split("\f")
if pages[-1].strip()=="":
    pages.pop()
assert len(pages)==35
base="zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen".split()
tens="twenty thirty forty fifty sixty seventy eighty ninety".split()
words={w:i for i,w in enumerate(base)}
for i,t in enumerate(tens,2):
    words[t]=i*10
    for j,w in enumerate(base[1:10],1):
        words[t+"-"+w]=10*i+j
words.update({w+"th":n for w,n in list(words.items()) if n>=6 and (n<20 or "-" in w)})
words.update(first=1,second=2,third=3,fourth=4,fifth=5,eighth=8,ninth=9,twelfth=12,octave=8)
word_re=re.compile(r"(?<![\w-])("+"|".join(sorted(words,key=len,reverse=True))+r")(?![\w-])",re.I)
digit_re=re.compile(r"(?<![\d.])\d+(?!\d|\.\d)")
nums=C.defaultdict(lambda: C.defaultdict(set))
decimals=C.defaultdict(set)
bib=False
for j,page in enumerate(pages,1):
    page=re.sub(r"^\s*"+str(j)+r"\s*$","",page,flags=re.M)
    page=re.sub(r"(?m)^.*(?:PINGYOU LTD|THE FIBONACCI GEOMETRY OF ELEVEN SQUARES).*?$","",page)
    if "References" in page:
        page, bibliog=page.split("References",1)
    else:
        bibliog=""
    if j==35:
        bibliog+=pages[34].split("References",1)[-1] if not bibliog else ""
    page=re.sub(r"\b1 +153 +304\b","1153304",page)
    if j==29:
        page=re.sub(r"\b1022\b","10^22",page)
    for m in re.finditer(r"(?<!\d)(?:\d+)?\.\d+",page):
        decimals[m[0]].add(j)
    # Dotted section/equation labels have the same lexical form as decimals;
    # the separate decimal-like table retains them but never counts them as ints.
    for m in digit_re.finditer(page):
        n=int(m[0])
        nums[n]["numeral"].add(j)
        if re.search(r"[−-]\s*$",page[max(0,m.start()-5):m.start()]):
            nums[n]["preceded-by-minus"].add(j)
    for m in word_re.finditer(page):
        nums[words[m[0].lower()]]["word"].add(j)
    for m in re.finditer(r"(?<![A-Za-z0-9_.])\d+(?![A-Za-z0-9_]|\.\d)",bibliog):
        nums[int(m[0])]["reference"].add(j)
# Restore atoms in explicit display constructs where layout extraction diverges.
for n,pp in {10**22:29,106:33,143:33,145:33,1153304:33,2306608:33,
             124609:9,55:3,121:3}.items():
    nums[n]["layout-check"].add(pp)

def match(s):
    # Whole decimal token, not a substring of a hash, identifier, fraction
    # decimal, or longer integer. Dates and labels can still match. Signed matches are
    # left contextual because x-7 and -7 have the same glyphs.
    s=re.sub(rb"(?i)\b(?:THM|LEM|HYP|CONJ|MISTAKE|PROP|COR|DEF)[- _]\d+\b",b"",s)
    return {n for m in re.finditer(rb"(?<![A-Za-z0-9_.])\d{1,23}(?![A-Za-z0-9_]|\.\d)",s)
            if (n:=int(m[0])) in nums}

hist=C.defaultdict(list)
for rec in git("log",ref,"--format=%H%x09%as%x09%s%n%b%x00").split(b"\0"):
    fields=rec.lstrip(b"\n").split(b"\t",2)
    if len(fields)!=3: continue
    sha,date,body=fields
    for n in match(body):
        hist[n].append((date.decode(),sha.decode(),body.decode("utf8","replace").splitlines()[0]))

selected = ("01-canon/","05-knowledge/","06-writeups/","07-reflections/")
extension = (".md",".txt",".tex")
def valid(p):
    return p.startswith(selected) and p.endswith(extension)
paths={}
for line in git("ls-tree","-rz",ref).split(b"\0"):
    if b"\t" not in line: continue
    stat,p=line.split(b"\t",1)
    p=p.decode("utf8","replace")
    if valid(p): paths[stat.split()[2].decode()]=(p,"HEAD")

for rec in git("log",ref,"--format=%x00%H%x00","--raw","--no-abbrev","--no-renames",
               "--","01-canon","05-knowledge","06-writeups","07-reflections").split(b"\0")[1:]:
    if re.fullmatch(rb"[0-9a-f]{40}",rec):
        sha=rec.decode()
        continue
    for line in rec.splitlines():
        if not line.startswith(b":") or b"\t" not in line: continue
        stat,p=line.split(b"\t",1)
        p=p.decode("utf8","replace")
        oid=stat.split()[3].decode()
        if valid(p) and oid.strip("0"):
            paths.setdefault(oid,(p,sha))

def batch(args):
    return S.Popen(["git","-C",repo,"cat-file",*args],stdin=S.PIPE,stdout=S.PIPE,
                   env=dict(__import__("os").environ,GIT_NO_LAZY_FETCH="1"))
p=batch(["--batch-all-objects","--batch-check=%(objectname) %(objecttype) %(objectsize)","--unordered"])
available={}
for line in p.stdout:
    oid,t,size=line.decode().split()
    if t=="blob" and oid in paths:
        available[oid]=int(size)
assert p.wait()==0
p=batch(["--batch-command"])
hits=C.defaultdict(list)
skipped=0
for oid,(path,sha) in paths.items():
    size=available.get(oid,0)
    if not 0<size<=2_000_000:
        skipped+=1
        continue
    p.stdin.write(("contents "+oid+"\n").encode());p.stdin.flush()
    h=p.stdout.readline().split()
    assert h[1]==b"blob",(h,oid)
    data=p.stdout.read(size)
    assert p.stdout.read(1)==b"\n"
    ns=match(data)
    title=next((s.strip(b"# ").decode("utf8","replace")[:160] for s in data.splitlines()[:24]
                if s.startswith(b"# ") and len(s)>3),"")
    for n in ns:
        nm=str(n)
        score=(12*(n in match(Path(path).name.encode()))+9*(n in match(title.encode()))
               +4*(sha=="HEAD")+4*(path.startswith("01-canon/") or path.startswith("07-reflections/"))
               -6*bool(re.search(r"/(?:inputs?|sources?|archive|incoming)/",path,re.I))
               -min(8,len(ns)//9)-min(4,len(path)//70))
        hits[n].append((score,path,sha,title))
p.stdin.close()
assert p.wait()==0
def pp(n,k):
    return ",".join(map(str,sorted(nums[n][k])))
with (dest/"integer-atlas.tsv").open("w") as out:
    print("integer\tprinted_pages\tword_pages\tminus_context_pages\tlayout_check_pages\tbibliography_pages\tcommit_message_hits\tfirst_commit\tlast_commit\tmatched_blob_versions\tranked_repo_examples",file=out)
    for n in sorted(nums):
        h=sorted(hist[n],key=lambda h:h[0],reverse=True)
        unique={}
        for s,path,sha,title in sorted(hits[n],key=lambda x:(-x[0],x[1],x[2])):
            unique.setdefault(path,(sha,title))
        sample=" | ".join(f"{path}@{(ref if sha=='HEAD' else sha)[:12]} :: {title}" for path,(sha,title) in list(unique.items())[:4])
        commit=lambda item: f"{item[0]} {item[1][:12]} {item[2]}" if item else ""
        fields=[n,*(pp(n,k) for k in ("numeral","word","preceded-by-minus","layout-check","reference")),
                len(h),commit(h[-1] if h else None),commit(h[0] if h else None),len(hits[n]),sample]
        print("\t".join(str(x).replace("\t"," ") for x in fields),file=out)
with (dest/"decimal-and-label-atlas.tsv").open("w") as out:
    print("token\tpages",file=out)
    for s,ppp in sorted(decimals.items()):
        print(s,"\t",",".join(map(str,sorted(ppp))),sep="",file=out)
print(dict(pages=len(pages),integer_values=len(nums),decimal_and_label_values=len(decimals),
           commit_count=int(git("rev-list","--count",ref)),candidate_blob_versions=len(paths),
           scanned_blob_versions=len(paths)-skipped,skipped=skipped,
           integers_with_blob_hits=sum(bool(hits[n]) for n in nums),
           integers_with_any_hit=sum(bool(hits[n] or hist[n]) for n in nums)))
