# The sharp triangle omission threshold holds at every order

The [sharp large-order criterion](./tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md) and [Euler's internal-triangle fence](./tournament-triangle-omission-sharp-down-to-fourteen.md) leave three parameter triples (n,q,r): (7,2,6), (10,3,12), (13,4,18). The exact constrained graph replay below closes all three. Hence for n≥3 and positive target distance d=n−2−q, a universal per-edge omission cap q suffices **iff n>3q**. In the sufficient range the same q-cap is necessary for an individual bank because a one-edge switching difference tests the full star of triangle reports through that edge.

## How the last cases are eliminated

First regenerate the sorted degree sequences allowed by Euler's two triangle floors and degree prefix bound. Then realize each surviving degree sequence as a simple graph by choosing neighbors of a largest residual degree vertex, removing it, and recursing on the reduced degrees. This gives all labeled realizations for the fixed sorted degree order. Isolated vertices can be appended. For each realization use the actual triangle count in the lower bound r(n−q)−Σd_v²+4t₃. If that bound is below d, check cut-minimality on subsets of nonisolated sites. This is sufficient (and even a weaker necessary check would be safe): for each fixed intersection with the nonisolated sites, inclusion of isolated sites only changes the total size of the cut; the smallest capacity lies at an endpoint, and the all-isolates endpoint is checked by complementing the subset.

For any remaining support, identify the active triangles (odd intersection with the support). Inactive triangles need never be omitted; omitting them can only use capacity without helping. Suppose we keep at most d−1 active triangles. Each edge e needs at least max(0, activeDegree(e)−q) kept triangles passing through it. This integer covering question is exact. Branch on an edge of positive demand and add any not-yet-chosen active triangle through it. If no demand remains, that would certify a counterexample. The two pruning rules, maximum demand≤remaining budget and total demand≤3·remaining budget, follow from one triangle having three edges.

| Labels | Sequences after both triangle floors | Graph realizations | Below distance by actual triangle term | Also switching-minimal | Feasible surviving bank below distance |
|---:|---:|---:|---:|---:|---:|
| 7 | 1 | 17 | 6 | 4 | 0 |
| 10 | 3 | 5104 | 31 | 18 | 0 |
| 13 | 1 | 61960 | 0 | 0 | 0 |

These are exact counts in the replay order, not isomorphism class counts. No hypothesis about samples, primes, or arithmetic Frobenius enters the argument.

```js
function solve(n,q,r) {
  const dist=n-2-q,D=(n-1)>>1,lim=r*(n-q)-dist;
  const d=[], dslist=[];
  function degrees(S,Q) {
    if(!S) {
      if(Q<=lim)return;
      let m=d.length,s=0,B=0;
      for(let k=1;k<=m;k++){
        s+=d[k-1];
        const l=Math.max(0,s-r,Math.ceil((s-Math.floor(k*(n-k)/2))/2));
        if(l>k*(k-1)/2)return;
        const h=[];
        for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)h.push(Math.max(0,d[i]+d[j]-m-k+2));
        h.sort((a,b)=>a-b);
        B=Math.max(B,h.slice(0,l).reduce((x,y)=>x+y,0)+Math.max(0,Math.ceil((4*l*l-k*k*l)/(3*k))));
      }
      if(Q-4*B>lim)dslist.push([...d]);return;
    }
    const N=n-d.length,cap=d.at(-1)??D;
    if(!N||S>N*cap||Q+Math.floor(S/cap)*cap*cap+(S%cap)**2<=lim)return;
    for(let x=Math.min(cap,S);x>=Math.ceil(S/N);x--){
      d.push(x);
      let s=0,ok=true;
      for(let k=1;k<=d.length;k++){
        s+=d[k-1];
        if(s>k*(k-1)+d.slice(k).reduce((a,b)=>a+Math.min(k,b),0)+Math.min(S-x,(N-1)*Math.min(k,x))){ok=false;break;}
      }
      if(ok)degrees(S-x,Q+x*x);
      d.pop();
    }
  }
  degrees(2*r,0);
  const E=[],id=Array.from({length:n},()=>[]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id[i][j]=E.length;E.push([i,j]);}
  const a=new Int32Array(n);
  const w=new Uint8Array(1<<n);
  for(let x=1;x<w.length;x++)w[x]=1+w[x&(x-1)];
  let generated=0, close=0, cuts=0, fail=0;
  for(const d of dslist){
    const m=d.length, df=[...d], sq=d.reduce((s,x)=>s+x*x,0);
    function test(){
      generated++;
      let t=0;
      for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(a[i]>>j&1)t+=w[a[i]&a[j]];
      if(3*(r*(n-q)-sq)+4*t>=3*dist)return;
      close++;
      for(let S=1;S<1<<m;S++){
        let cross=0,k=w[S];
        for(let i=0;i<m;i++)if(S>>i&1)cross+=w[a[i]&~S];
        if(2*cross>k*(n-k))return;
      }
      cuts++;
      const H=[], occ=E.map(()=>[]);
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(((a[i]>>j)^(a[i]>>k)^(a[j]>>k))&1){
        const v=[id[i][j],id[i][k],id[j][k]];
        for(const e of v)occ[e].push(H.length);
        H.push(v);
      }
      const req=occ.map(x=>Math.max(0,x.length-q)),chosen=new Uint8Array(H.length);
      function cover(left){
        let s=0,h=0,imax=-1;
        for(let i=0;i<req.length;i++)if(req[i]>0){s+=req[i];if(req[i]>h){h=req[i];imax=i;}}
        if(!s)return true;
        if(h>left||s>3*left)return false;
        for(const z of occ[imax])if(!chosen[z]){
          chosen[z]=1;for(const e of H[z])req[e]--;
          if(cover(left-1))return true;
          chosen[z]=0;for(const e of H[z])req[e]++;
        }
        return false;
      }
      if(cover(dist-1))fail++;
    }
    function graph(){
      let i=-1, mx=0;
      for(let j=0;j<m;j++)if(df[j]>mx){mx=df[j];i=j;}
      if(i===-1){test();return;}
      const vs=[];
      for(let j=0;j<m;j++)if(j!==i&&df[j]>0)vs.push(j);
      if(vs.length<mx)return;
      df[i]=0;
      function nbr(z,left){
        if(!left){graph();return;}
        for(let k=z;k<=vs.length-left;k++){
          const j=vs[k];df[j]--;a[i]|=1<<j;a[j]|=1<<i;
          nbr(k+1,left-1);
          a[i]^=1<<j;a[j]^=1<<i;df[j]++;
        }
      }
      nbr(0,mx);df[i]=mx;
    }
    graph();
  }
  return [dslist.length,generated,close,cuts,fail];
}
for (const [n,q,r,expected] of [
  [7,2,6,[1,17,6,4,0]], [10,3,12,[3,5104,31,18,0]], [13,4,18,[1,61960,0,0,0]]
]) {
  const got=solve(n,q,r);
  if (String(got)!==String(expected)) throw Error(String(got));
}
```
