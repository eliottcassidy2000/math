# Depth four: branching gap tapes still force prime arithmetic progressions

Consider consecutive primes >5 with half-gaps in two bands {B,B+1,B+2} and {B+H,B+H+1,B+H+2}, with B≥1, H≥17. Suppose fourth absolute differences stay above 6 and in one class mod 4 on the windows in question. Then the whole run has length **O(log(2+B+H))**. The [depth-three proof](https://github.com/eliottcassidy2000/math/blob/9a57d81108ed44d4c2c3465646ef2a4fb39e7497/research/gilbreath-depth-three-six-value-mod-four-prime-wheel.md) forced a periodic *tape* by excluding branches. At depth four that is false even for exact constant output. What is periodic in the exceptional case is a *marked partial sum* of the tape.

## Affine windows and the wheel

Subtract B+1 so the initial errors lie in [−1,1]. At levels t≤4 the value is αH+β with α∈{0,1}, |β|≤2^t, for H≥17, by sign dominance when slopes differ (the comparison uncertainty is at most 16). Equal slopes take an absolute difference of their offsets. Evaluate all 6⁵ windows once with H=34: those of slope 0 have values 0..6, and those of slope 1 have offsets β from −10 through 2. The two ranges are separated (slope one gives ≥7 at H=17). So the requested class mod 4 is the class of β after subtracting H, and hot means slope one.

Keep four half-gap letters plus first-prime address mod 15. A transition appends a fifth letter and checks the six boundary primes against the 3–5 wheel, and checks the hot residue. For each B,H mod 15 and β mod 4, compute strongly connected components. The 900 graphs contain **1,344** cyclic components; a path hits at most one, with at most 24 noncyclic vertices. Simple cycles have lengths 8 or 16. There are **12** branching components, each with 20 states, in 10 phase graphs. Every branching component lies wholly on exact β=−2, so replacing the mod-4 test by that exact height does not remove the branch. For instance, in phases B=0, H=13 mod 15 at prime phase 13, the common state starting with letters 2014 permits repeatable 8-blocks 20143541 and 20145341. Letters 0,1,2 stand for the low band, 3,4,5 for the high band. The distinct blocks are not claims of actual consecutive-prime realizability.

## The phase stride

For each branching component, pick the first branch vertex returned by the deterministic replay and mark its phase 0. Propagate phase +1 mod 8 along every internal edge. All assignments are consistent. Every length-eight walk from phase 0, 2, 3, 4, 6, or 7 uses exactly four high letters and sums eight band offsets; the two other phases admit offset sums 6, 8, and 10. It suffices to sample just phase 0: every eight successive edges from it advance the ordinary prime values by **16B+8H+16**, whether or not the intervening choices repeat. Reaching one usable phase costs at most seven edges. In a simple cyclic component sample each complete period, using the period's fixed stride ≤32(B+H+2). The rest of the path has bounded length, and sampling loses at most a bounded factor (16). For an arithmetic progression of actual primes with stride A, every prime q up to half its length must divide A, otherwise at least two sampled primes would be divisible by q. The elementary primorial estimate gives O(log A) for the sampled length, hence the result for the whole run.

**Actual example.** Consecutive primes 3529369, 3529417, 3529423, 3529433, 3529441, 3529451, 3529499, 3529543 have half-gaps (24,3,5,4,5,24,22), bands B=3,H=19 and fourth differences (17,17,17). This is an actual prime-run result under the band and residue hypotheses, not a general deduction from Gilbreath's wall condition.

```js
const build=((H0=18,q=3,rq=3,d=3,w=2)=>{
const U=w+1,K=2*U,L=K**d,E=Array.from({length:L*q},()=>[]),mod=(x,p)=>(x%p+p)%p,gcd=(x,y)=>y?gcd(y,x%y):x,ok=Array.from({length:q},(_,i)=>gcd(i,q)===1);
function diff(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
const tuples=Array.from({length:L*K},(_,i)=>Array.from({length:d+1},(_,j)=>Math.floor(i/K**(d-j))%K));
let answers=[];
for(let b=0;b<q;b++)for(let h=0;h<q;h++){
 const H=H0+mod(h-H0,q), v=i=>i%U+Math.floor(i/U)*H;
 const steps=Array.from({length:K},(_,i)=>2*(b+v(i))%q);
 const bank=Array.from({length:rq},()=>[]);
 for(let i=0;i<tuples.length;i++){
  const t=tuples[i],y=diff(t.map(v));
  if(y<=w*2**(d-1))continue;
  bank[((y-H)%rq+rq)%rq].push([Math.floor(i/K)*q,(i%L)*q,t.map(x=>steps[x])]);
 }
 for(let y=0;y<rq;y++){
  for(const row of E)row.length=0;
  for(const [i,j,t] of bank[y])for(let r=0;r<q;r++)if(ok[r]){
   let z=r, good=true;
   for(const x of t){z=(z+x)%q;if(!ok[z]){good=false;break}}
   if(good)E[i+r].push(j+(r+t[0])%q);
  }
  const n=E.length, pre=new Int32Array(n).fill(-1),low=new Int32Array(n),id=new Int32Array(n).fill(-1),S=[],C=[];let cur=0;
  function dfs(v){low[v]=pre[v]=cur++;S.push(v);
   for(const u of E[v]){if(pre[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);} else if(id[u]<0)low[v]=Math.min(low[v],pre[u]);}
   if(low[v]===pre[v]){const c=[];for(;;){const u=S.pop();c.push(u);id[u]=C.length;if(u===v)break;}C.push(c);}
  }
  for(let i=0;i<n;i++)if(pre[i]<0)dfs(i);
  const cyclic=C.map(a=>+(a.length>1||E[a[0]].includes(a[0])));
  let cyc=[],branch=[];
  for(let i=0;i<C.length;i++)if(cyclic[i]){cyc.push(C[i].length);const B=C[i].filter(v=>E[v].filter(u=>id[u]===i).length>1);if(B.length)branch.push({nodes:C[i].map(v=>[v,E[v].filter(u=>id[u]===i)]),B});}
  const tC=new Int16Array(C.length),tA=new Int16Array(C.length);
  for(let i=0;i<C.length;i++){
   for(const v of C[i])for(const u of E[v])if(id[u]!==i){if(id[u]>=i)throw Error('SCC order');tC[i]=Math.max(tC[i],tC[id[u]]);tA[i]=Math.max(tA[i],tA[id[u]]);}
   tC[i]+=cyclic[i];tA[i]+=1-cyclic[i];
  }
  answers.push({b,h,y,cyc,branch,nC:Math.max(...tC),nA:Math.max(...tA)});
 }
}
return answers;
});
const checkStride=((R,q=15,d=4)=>{
const report=[];
for(const {b,h,y,branch} of R)for(const g of branch){
 const E=new Map(g.nodes), [v]=g.B;const p=new Map([[v,0]]),Q=[v];let ok=true;
 for(let t=0;t<Q.length;t++)for(const u of E.get(Q[t])){const z=(p.get(Q[t])+1)%8;if(!p.has(u)){p.set(u,z);Q.push(u);}else if(p.get(u)!==z)ok=false;}
 const C=Array.from({length:8},()=>new Set());
 const a=v=>Math.floor(v/(q*6**(d-1)));
 function path(v,i,H,S,z){if(i===8){C[z].add([H,S].join(","));return;}
   const j=a(v);for(const u of E.get(v))path(u,i+1,H+(j>=3),S+j%3,z);}
 if(ok)for(const [v,k] of p)path(v,0,0,0,k);
 report.push({b,h,y,ok, C:C.map(x=>[...x].sort())});
}
return report;
});
const G=build(34,15,4,4);
if(G.reduce((s,x)=>s+x.cyc.length,0)!==1344||
   Math.max(...G.map(x=>x.nC))!==1||Math.max(...G.map(x=>x.nA))!==24)
  throw Error("cyclic path census");
if(G.some(x=>x.cyc.some(n=>![8,16,20].includes(n))||
             x.cyc.filter(n=>n===20).length!==x.branch.length||
             x.branch.some(b=>b.nodes.length!==20)))
 throw Error("cycle shape");
const branched=G.filter(x=>x.branch.length),s=checkStride(branched,15,4);
const expect=[["4,8"],["4,10","4,6","4,8"],["4,8"],["4,8"],
              ["4,8"],["4,10","4,6","4,8"],["4,8"],["4,8"]];
if(branched.length!==10||s.length!==12||s.some(x=>!x.ok||
   JSON.stringify(x.C)!==JSON.stringify(expect)))throw Error("stride");
const letters=Array.from({length:6**5},(_,i)=>[4,3,2,1,0].map(j=>Math.floor(i/6**j)%6));
function D(a){while(a.length>1)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0];}
const word=i=>Math.floor(i/15).toString(6).padStart(4,"0");
for(const x of branched)for(const B of x.branch)for(const [v,N] of B.nodes)
 for(const u of N){
  let w=(word(v)+word(u).at(-1)).split("").map(Number);
  if(D(w.map(k=>k%3+34*(k>=3)))!==32)throw Error("branch not constant");
 }
const other=letters.map(w=>D(w.map(k=>k%3+34*(k>=3))));
if([...new Set(other.filter(x=>x<=16))].sort((x,y)=>x-y).join()!=="0,1,2,3,4,5,6"||
   [...new Set(other.filter(x=>x>16).map(x=>x-34))].sort((x,y)=>x-y).join()!=="-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,0,1,2")
 throw Error("affine range");
```
