# Six odd-clock triangles return at order 28, then 56

After [the four-triangle return](https://github.com/eliottcassidy2000/math/blob/d04906df37cc14b68e64dc0b8337466a45113afc) and [Euler's five-triangle return](https://app.slack.com/archives/C0CR5PHT4LR/p1796992321905549?thread_ts=1796962312.723429&cid=C0CR5PHT4LR), take six distinct third-slot triangles at one fixed directed edge and multiply them in any order, each once. On the first normalized inverse digit the product has exact order **28 at width nine** and **56 at every odd width at least eleven**. An order of six distinct labels is conjugate to every other order by relabelling. This is a binary return, not an exact integral order.

Writing D=x+1, U=x³+x+1, V=x³+x²+1, the minimal polynomials are D³UV at width nine and D⁶U²V² at every larger width. The new nontrivial roots have order seven, since x⁷+1=DUV. Thus the largest exponents contributing to the power of two are 3 and 6, respectively. The result makes no analogous rule for all even-length words.

## Finite cores and orbit compression

As in [the three-triangle core proof](odd_clock_three_triangle_affine_holonomy_order_96_20261211.md), freeze every pair touching none of the six marked slots. A remaining configuration consists of a triple and r pairs, with every remaining pair touching a marked slot. There are 3+2r core labels, so r=2,…,6, according to width. Each triangle is identity if its slot is in the triple; otherwise, it replaces its partner by the sum of the three other partners in the four-element block. The five core dimensions are 105, 945, 6300, 27720 and 60480. At width nine only the first type occurs; at width eleven the second appears; all larger widths contain a copy of that second core by freezing extra pairs. The maximal possible core occurs at width seventeen, so checking these five types proves a statement at every width.

To certify an annihilator it is unnecessary to test 60,480 columns: permutations of the unmarked core labels commute with every marked triangle. A basis configuration is determined up to that symmetry by the partners of the marked slots, recording an actual marked partner by name, an unmarked partner by a single star, and membership in the triple by zero. Matching edges among unmarked labels are absent by construction, so two configurations with the same record differ by a permutation of those labels. It suffices to test one representative per record. The five core checks need only 105, 215, 120, 21 and 1 representative, respectively. On them polynomial evaluation gives D³UV on the first core, and D⁶U²V² on every later core. For each irreducible factor the replay removes a copy and verifies failure, proving minimality, not just a common upper bound. Binary scalar Krylov checks suggest the candidate; only the orbit-complete verification is used in the proof.

```js
function core(t,r){
 const p=3+2*r,W=[],map=new Map(),A=Array.from({length:p},(_,i)=>i),a=Array(p).fill(0);
 function rec(L){
  if(!L.length){let s=String.fromCharCode(...a);map.set(s,W.length);W.push(s);return;}
  let marked=L.filter(i=>i<t).length;if(2*marked<L.length)return;
  let u=L[0];for(let k=1;k<L.length;k++){let v=L[k];if(u>=t&&v>=t)continue;
   a[u]=v+1;a[v]=u+1;rec(L.slice(1,k).concat(L.slice(k+1)));a[u]=a[v]=0;}
 }
 for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)for(let k=j+1;k<p;k++)rec(A.filter(v=>v!==i&&v!==j&&v!==k));
 const reps=new Map();
 for(let i=0;i<W.length;i++){const sig=Array.from(W[i].slice(0,t),x=>Math.min(t+1,x.charCodeAt(0))).join(",");
 if(!reps.has(sig))reps.set(sig,i);}
 let n=W.length, col=Array.from({length:t},()=>new Int32Array(3*n));
 for(let j=0;j<n;j++){
  let x=Array.from(W[j],s=>s.charCodeAt(0)), S=A.filter(i=>!x[i]);
  for(let k=0;k<t;k++){
   let v=x[k]-1;if(v<0){col[k][3*j]=j;col[k][3*j+1]=j;col[k][3*j+2]=j;continue;}
   for(let b=0;b<3;b++){let u=S[b];x[k]=u+1;x[u]=k+1;x[v]=0;let i=map.get(String.fromCharCode(...x));if(i===undefined)throw Error("map");col[k][3*j+b]=i;x[k]=v+1;x[v]=k+1;x[u]=0;}
  }
 }
 return {n,col,reps:[...reps.values()]};
}
function degree(x){return x.toString(2).length-1;}
function rem(a,b){while(a&&degree(a)>=degree(b))a^=b<<BigInt(degree(a)-degree(b));return a;}
function div(a,b){let q=0n;while(a&&degree(a)>=degree(b)){let c=BigInt(degree(a)-degree(b));q^=1n<<c;a^=b<<c;}return q;}
function mul(a,b){let z=0n;while(b){if(b&1n)z^=a;b>>=1n;a<<=1n;}return z;}

function verify(t,r,pol,fac){
  const {n,col,reps}=core(t,r);let d=degree(pol),hit=fac.map(()=>false);
  const polys=[pol,...fac.map(f=>div(pol,f))],taps=polys.map(p=>Array.from({length:d+1},(_,j)=>Number((p>>BigInt(j))&1n)));
  for(let index of reps){
   let v=new Uint8Array(n),w=new Uint8Array(n);v[index]=1;
   let res=polys.map(()=>new Uint8Array(n));
   for(let k=0;k<=d;k++){
     for(let z=0;z<res.length;z++)if(taps[z][k])for(let i=0;i<n;i++)res[z][i]^=v[i];
     if(k===d)break;
     for(let z=0;z<t;z++){let a=col[z];for(let i=0;i<n;i++){const p=3*i;w[i]=v[a[p]]^v[a[p+1]]^v[a[p+2]];}[v,w]=[w,v];}
   }
   if(res[0].some(x=>x))throw Error("not annihilator "+[t,r,index]);
   for(let j=1;j<res.length;j++)hit[j-1] ||= res[j].some(x=>x);
  }
  if(!hit.every(Boolean))throw Error("not minimal "+[t,r,hit]);
  return {r,n,representatives:reps.length,d};
}
const f=[3n,11n,13n],base=f.reduce(mul,1n);
const out=[2,3,4,5,6].map(r=>verify(6,r,r===2?mul(base,5n):mul(mul(base,base),17n),f));
console.log(out);
```
