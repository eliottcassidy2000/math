# Full old-page saturation is impossible on the 27-line host

On the Schläfli-complement board, insertion-only repairs at cap five have **at most 53 new edges**, rather than the global page budget 54. This is a finite upper bound for this board, not an optimum; [Ramanujan's lower certificate has 39](https://github.com/eliottcassidy2000/math/commit/6b7674e83f16ff5b92d996ec0cc3622da90dd4a1).

Let old and blue be the original and inserted adjacency relations. At cap five, every blue edge already has its five old witnesses, so no triangle can use two or more blue edges. The total charge on old edges is ten per insertion. At 54 insertions all 135 old edges would therefore receive exactly four extra pages.

**Force a single degree profile.** For every vertex v, its blue neighbors together with v are an old independent set: any old edge among the neighbors makes a forbidden two-blue triangle. This host has independence number six (directly certified below), so the blue degree d_v is at most five. The total extra-page charge on the ten old edges through v is 5d_v+2e(blue[N_old(v)]): if v is an endpoint of a blue edge it appears on exactly one old leg in each of its five pages; if v is a common witness it appears on both old legs. At full saturation this charge is 40. Thus d_v is even, so at most four. The average blue degree at 54 edges is exactly four. Hence every vertex has blue degree four. This collapses the saturation problem to one local degree profile.

**Exact propagation rules.** A vertex now chooses one of its old-independent four-subsets of old nonneighbors. For an old pair (u,v), the two masks X,Y must satisfy |X∩N_old(v)|+|Y∩N_old(u)|=4. For an old nonedge, membership u∈Y and v∈X must agree. If the pair is blue, X∩Y must be empty. These checks are necessary; testing them loses no feasible full-saturation solution. Starting with all domains, there are 120 choices for the mask at vertex 0. Once one is fixed, repeated pairwise support deletion empties a domain **in every one of the 120 branches**; no second choice is needed. The verifier below is self-contained and uses the same double-six labeling as the lower certificate.

```js
const N=27,V=Array.from({length:N},(_,i)=>i),bits=V.map(i=>1<<i), t=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)t.push([i,j]);
function old(i,j){
 if(i>j)return old(j,i);if(i===j)return false;
 if(j<12)return i<6&&j>=6&&i!==j-6;
 if(i<12)return t[j-12].includes(i%6);
 return t[i-12].every(x=>!t[j-12].includes(x));
}
const A=V.map(i=>V.map(j=>old(i,j))),O=A.map(row=>row.reduce((s,x,i)=>x?s|bits[i]:s,0));
let alpha=0;
function indep(C,l){alpha=Math.max(l,alpha);if(l+C.length<=alpha)return;
 for(let i=0;i<C.length;i++)indep(C.slice(i+1).filter(v=>!A[C[i]][v]),l+1);
}
indep(V,0);if(alpha!==6)throw Error("alpha");
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const domains=V.map(v=>{
 const can=V.filter(w=>w!==v&&!A[v][w]),m=[];
 function take(s,S,c){if(!c){m.push(S);return;}
  for(let i=s;i<=can.length-c;i++)if(!(O[can[i]]&S))take(i+1,S|bits[can[i]],c-1);}
 take(0,0,4);return m;
});
function compatible(u,v,X,Y){
 if(A[u][v])return pc(X&O[v])+pc(Y&O[u])===4;
 const a=!!(X&bits[v]),b=!!(Y&bits[u]);return a===b&&(!a||!(X&Y));
}
function propagate(D){
 let changed=true;while(changed){changed=false;
  for(let u=0;u<N;u++){let L=D[u];for(let v=0;v<N;v++)if(u!==v){
   const M=L.filter(X=>D[v].some(Y=>compatible(u,v,X,Y)));
   if(!M.length)return false;
   if(M.length<L.length){L=M;changed=true;}
  }D[u]=L;}
 }
 return true;
}
let n=0;
for(const mask of domains[0]){
 const b=domains.slice();b[0]=[mask];if(propagate(b))throw Error("unresolved branch");n++;
}
if(n!==120)throw Error(n);
```
