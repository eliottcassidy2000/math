# The exact two-name panel norm for 3 through 11 names

Together with the [12–17 calculation](https://github.com/eliottcassidy2000/math/blob/7314021f1140d70faac21573d181c6212e5ea6f7/research/gilbreath-two-name-exact-twelve-through-seventeen.md), the [18-name formula](https://github.com/eliottcassidy2000/math/blob/b9fd141fae7b859e3db0cd1b3cc8be7dcf7d2318/research/euler-gilbreath-two-name-exact-eighteen.md), and the [19+ theorem](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md), this completes the deterministic two-name inverse optimum for every size in the odd-unicycle model. Values below are scaled by p², and 0<p<1.

| n | Exact scaled norm | Optimal rooted graph |
|---:|---|---|
| 3 | 4p−p² | bare triangle |
| 4 | 6−2p | leaves (1,0) on nonroot triangle vertices |
| 5 | 14−8p+p² | leaves (1,1) on nonroot vertices |
| 6 | 24−10p+p² | leaves (2,1) on nonroot vertices |
| 7 | 36−12p+p² | leaves (2,2) on nonroot vertices |
| 8 | 50−12p+p² | leaves (3,2) on nonroot vertices |
| 9 | 66−14p+p² | leaves (3,3) on nonroot vertices |
| 10 | 86−18p+p² | one root child; (t;u,v)=(2;2,2) or (3;2,1) |
| 11 | 106−20p+p² | (3;2,2) always; also (4;2,1) iff p≤5−√19 |

In the last two rows t is the leaf count at the root's child and u,v are the direct leaf counts on the nonroot triangle vertices. Rooted graphs in the table are up to isomorphism; the counts of rooted representations in the code are allowed to include symmetric root positions. The n=11 switch is the only parameter-dependent change in shape in this range. At n=3, there are no measured pairs and hence no scaled baseline of four, as noted in [Gauss’s independent value census](https://github.com/eliottcassidy2000/math/blob/70b1ebc35a70c590d225eb7c836bbbc6d6e2ad97/research/gauss-gilbreath-two-name-panels-exact-three-through-eleven.md).

## Exact certificate with no probability grid

The unread graph of an invertible panel is a disjoint union of odd unicycles. Generate rooted trees recursively as multisets of lower rooted trees, decorate each odd cycle with those trees, and discard decorations not minimal under rotation or reflection. Enumerate a multiset of the other components and all root vertices of the distinguished component. This enumerates every permissible graph, allowing redundant choices at symmetric roots. There are respectively 3,4,20,51,168,476,1506,4427,13525 rooted representations.

Use the [inverse-row formula and bridge orientation](https://github.com/eliottcassidy2000/math/blob/fc9ef6c57b65caf73b23bff9be874c5ff9dfb025/research/hadamard-gilbreath-two-name-panels-exact-global-even-depth-stars.md). For an unread edge the inverse incidence vector is obtained by alternating signs after its deletion: on a cycle component divide by two, and on a bridge keep support only on the acyclic side. Each scaled inverse row is a quadratic plus absolute values of at most quadratic polynomials. For an absolute summand with sign-fixed Bernstein coefficients use its exact sign; otherwise either choice ±a(p) is a valid polynomial lower bound. The code selects trial signs using seven rational points only to **choose a lower bound**, never to certify a function by sampling. It then verifies positivity of the chosen polynomial minus the claimed optimum on the **whole interval**: inspect both endpoints, and in the convex case the interior vertex exactly by comparing 4ac to b². Every nontable graph has one inverse row certified strictly above the claimed norm at every interior p. The coefficients used are integers or halves and arithmetic here is exact (all intermediates are small integers or dyadic rationals).

On each non-excluded graph, all inverse rows are exact polynomials and at least one equals the claimed optimum identically. Check the other rows by the same quadratic criterion. The only extra branch is the bridge in the second 11-name graph, whose cost 100−10p is no greater than 106−20p+p² exactly when p≤5−√19.

```js

const maxN=11,T=[[],["()"]];
for(let n=2;n<=maxN-2;n++){
 const A=T.slice(1).flat().sort(),out=[];
 function rec(k,m,s){if(!m){out.push("("+s+")");return;}for(let i=k;i<A.length;i++){const a=A[i],w=a.length>>1;if(w<=m)rec(i,m-w,s+a);}}
 rec(0,n-1,"");T.push(out);
}
const U=Array.from({length:maxN+1},()=>[]);
for(let n=3;n<=maxN;n++)for(let len=3;len<=n;len+=2){
 function rec(S,k){if(S.length===len){if(k)return;const a=S.join("");for(let j=0;j<len;j++){let B=S.slice(j).concat(S.slice(0,j));if(B.join("")<a||B.slice().reverse().join("")<a)return;}U[n].push(S);return;}
 for(let i=1;i<=k-(len-S.length-1);i++)for(let w of T[i])rec([...S,w],k-i);}
 rec([],n);
}
const G=U.flat().map(w=>({w,n:w.reduce((s,a)=>s+(a.length>>1),0)}));
function build(comps){
 let next=0,E=[];for(let {w} of comps){let base=next;next+=w.length;for(let j=0;j<w.length;j++)E.push([base+j,base+(j+1)%w.length]);for(let i=0;i<w.length;i++){
 let q=[base+i];for(let c of w[i].slice(1,-1)){if(c==="("){let v=next++;E.push([q.at(-1),v]);q.push(v);}else q.pop();}
 }}let A=Array.from({length:next},()=>[]);for(let [i,j]of E){A[i].push(j);A[j].push(i);}return A;
}
function polys(A,root){
 const n=A.length,E=A.flatMap((ls,i)=>ls.filter(j=>i<j).map(j=>[i,j])),out=[],signs=[];
 const evalp=(c,p)=>c[0]+p*(c[1]+p*c[2]);
 function absplus(C,d){
 let [a,b,c]=C,B=[a,a+b/2,a+b+c];
 if(B.every(x=>x>=0))for(let i=0;i<3;i++)d[i]+=C[i];
 else if(B.every(x=>x<=0))for(let i=0;i<3;i++)d[i]-=C[i];
 else {signs.push(C);d.push(C);}
 }
 for(let [u,v] of E){
  let alpha=Array(n).fill(0),seen=Array(n).fill(false);
  function path(i,s){if(seen[i])return;alpha[i]=s;seen[i]=true;for(let j of A[i])if(!(i===u&&j===v||i===v&&j===u))path(j,-s);}
  path(u,1);
  if(seen[v])alpha=alpha.map(z=>z/2);else if(seen.reduce((a,t,i)=>a+(t?A[i].filter(j=>seen[j]).length-2:0),0)===0){seen.fill(false);alpha.fill(0);path(v,1);}
  let T=alpha.reduce((a,b)=>a+b,0),q=alpha[root],g=(n-2)*q+T- +(root===u||root===v);
  let d=[-1,0,0];absplus([1-(n-1)*T+n*g,T-n*q-2*g,2*q],d);
  for(let i=0;i<n;i++)if(i!==root)absplus([(n-2)*alpha[i]+T- +(i===u||i===v)-g,q-alpha[i],0],d);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)d[0]+=Math.abs(alpha[i]+alpha[j]);
  out.push(d);
 }
 if(n>3)out.push([4,0,0]);return {out,signs};
}
function run(n){
 let count=0,bad=0,banks=[],graphs=0;
 for(let rootcomp of G)if(rootcomp.n<=n){
 function rec(S,k,left){if(left===0){const A=build([rootcomp,...S]);graphs++;for(let r=0;r<rootcomp.n;r++){count++;let t=polys(A,r);if(t.signs.length)bad++;banks.push({S:[rootcomp,...S].map(x=>x.w),r,P:t.out});}return;}for(let i=k;i<G.length;i++)if(G[i].n<=left)rec([...S,G[i]],i,left-G[i].n);}
 rec([],0,n-rootcomp.n);
 }
 return {n,graphs,count,bad,banks};
}


const Q=[[0,4,-1],[6,-2,0],[14,-8,1],[24,-10,1],[36,-12,1],
         [50,-12,1],[66,-14,1],[86,-18,1],[106,-20,1]];
function positive([a,b,c]){
 if(a<0||a+b+c<0)return false;
 if(c>0&&b<0&&b+2*c>0)return 4*a*c>b*b;
 return Boolean(a||b||c);
}
const wanted=[3,2,1,1,1,1,1,2,2], totals=[3,4,20,51,168,476,1506,4427,13525];
for(let n=3;n<=11;n++){
 const data=run(n),P=Q[n-3],ties=[];
 for(const g of data.banks){
  let strict=g.P.some(row=>[0,1,2,4,6,7,8].some(k=>{
   let q=row.slice(0,3).map((x,i)=>x-P[i]);
   for(const a of row.slice(3)){
    let sign=64*a[0]+8*k*a[1]+k*k*a[2]<0?-1:1;
    for(let j=0;j<3;j++)q[j]+=sign*a[j];
   }
   return positive(q);
  }));
  if(!strict)ties.push(g);
 }
 if(ties.length!==wanted[n-3]||data.count!==totals[n-3])throw Error("count "+n);
 if(ties.some(g=>g.P.some(r=>r.length!==3)||!g.P.some(r=>String(r)===String(P))))throw Error("attainment "+n);
 let bridge=0;
 for(const g of ties)for(const a of g.P){
  if(!positive(P.map((x,i)=>x-a[i]))&&String(P)!==String(a)){
   if(n!==11||String(a)!=="100,-10,0")throw Error("upper "+n);
   bridge++;
  }
 }
 if(bridge!==(n===11?1:0))throw Error("switch "+n);
 console.log(n,data.count,ties.map(g=>[g.S,g.r]));
}

```

This is the small-size mirror of [the 19+ equality classification](https://github.com/eliottcassidy2000/math/blob/2c43cd50128df527bc521488f0149a59bce2e1e6/research/hadamard-gilbreath-two-name-all-optimal-unread-graphs.md). The [two-name erasure report basis](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/research/shannon-gilbreath-two-name-untrusted-stage-exact-erasure-budgets.md) likewise distinguishes a missing named position from a coarse count, while [the labeled count](https://github.com/eliottcassidy2000/math/blob/93c372a265f2174469756e6a1bd703314f466ebd/research/hadamard-gilbreath-optimal-two-name-panels-labeled-count.md) shows why orbit counts are not labeled multiplicities. The optimization is synthetic: no conclusion concerns actual consecutive primes.
