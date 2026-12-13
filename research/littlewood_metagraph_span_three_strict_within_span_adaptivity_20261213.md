# Six cuts are the first strict within-span adaptivity gap

In the exact paired cut history, at span three an active cut is one whose two crossing span-two bits agree. It asks whether one of its three span-three bits is the opposite bit. Connect active cuts whose three-bit banks overlap. Each connected component is a word w beginning and ending in 1, with no 00. See [span factorization](https://github.com/eliottcassidy2000/math/commit/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1) and [the previous adaptive upper bound](https://github.com/eliottcassidy2000/math/commit/446bde1954f9733e43bf6718e02d52098b647809).

There are two ways to use the earlier history. One may pick the best possible **fixed priority order after seeing the entire shorter-span history**, then scan in that order, skipping irrelevant bits. Or one may additionally change the ordering based on the span-three replies. The distinction is genuine.

| Component | Best fixed priority with skips | Best reply-adaptive |
|---|---:|---:|
| 110111 | 71/16 | 141/32 |
| 111011 | 71/16 | 141/32 |
| 111111 | 19/4 | 149/32 |

These are the only strict gaps among the twenty component shapes of width at most six. In particular no width-five-or-smaller component witnesses it. The six consecutive cuts in the last line ask for six length-three window ORs on eight bits. First scan all 8! priorities, and compare with the exact state recursion minimizing one plus the mean of its two children. Values are dyadic and exactly represented; the standalone replay is below.

An interior component of any one of these three types occurs at a specified start with probability 2^(-10): the six-bit agreement word must be bracketed by two zeros on each side. This uses fair independent shorter bits, not the blue-conditioned ensemble. Distinct components have disjoint query banks. Replacing their best fixed priorities by the better adaptive trees therefore saves at least **5/32768 per spine vertex** in the asymptotic rate, even over a comparator allowed to choose its entire span-three order after reading the shorter spans. This is a structural separation between different algorithm classes; it is not an improvement over published policies already using exact adaptive trees at these widths, and it does not claim a gap for components wider than six beyond the tested examples.

```javascript
const text=console.log;
const testWord = (w) => {
  const d=w.length, m=d+2, N=1<<m, U=N-1, tests=[];
  let sign=0;
  for(let i=0;i<d;i++) if (w[i]==="1") tests.push([7<<i,sign]); else sign^=1;
  const relevant=new Uint16Array(N*N);
  for(let k=0;k<N;k++) for(let o=k;;o=(o-1)&k) {
    let q=0;
    for(const [mask,b] of tests)
      if(!(mask&(b?o:k^o))) q|=mask&~k;
    relevant[k*N+o]=q;
    if(!o) break;
  }
  const memo=new Float64Array(N*N).fill(-1);
  function adapt(k,o) {
    const i=k*N+o, q=relevant[i];
    if(!q) return 0;
    if(memo[i]>=0) return memo[i];
    let v=Infinity;
    for(let t=q;t;t&=t-1){
      const p=t&-t;
      v=Math.min(v,1+(adapt(k|p,o)+adapt(k|p,o|p))/2);
    }
    return memo[i]=v;
  }
  const adaptive=adapt(0,0), priority=[], first=new Uint16Array(N);
  let fixed=Infinity;
  function evalFixed(k,o) {
    const q=relevant[k*N+o];
    if(!q)return 0;
    const p=first[q];
    return 1+(evalFixed(k|p,o)+evalFixed(k|p,o|p))/2;
  }
  function enumerate(avail) {
    if(fixed===adaptive)return;
    if(!avail){
      for(let q=1;q<N;q++)for(const p of priority)if(p&q){first[q]=p;break;}
      fixed=Math.min(fixed,evalFixed(0,0));
      return;
    }
    for(let t=avail;t;t&=t-1){
      const p=t&-t; priority.push(p);enumerate(avail^p);priority.pop();
    }
  }
  enumerate(U);
  return [adaptive,fixed];
};
let seen=0, gaps=[];
for(let d=1;d<=6;d++) for(let x=0;x<2**d;x++){
  const w=x.toString(2).padStart(d,"0");
  if(!w.startsWith("1")||!w.endsWith("1")||w.includes("00")) continue;
  seen++;
  const [a,f]=testWord(w);
  if(f>a) gaps.push([w,a,f]);
}
text({seen,gaps});
```
