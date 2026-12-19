# Seven or eight fixed repairs on the span-free 7-wheel

This is a different regime from [Shannon's three-read repair](https://github.com/eliottcassidy2000/math/blob/6bac7dd43361ecc747e99228e55d1b66abe2d8b3/research/shannon-gilbreath-frontier-one-wrong-read-three-checks.md) (trusted span and full wheel) and [Hadamard's four fixed or two adaptive reads](https://github.com/eliottcassidy2000/math/blob/12410d65a3df356d7e4588c12604422075aaf9cc/research/hadamard-gilbreath-spanfree-two-adaptive-four-fixed.md) (19-wheel, no span). Keep [Littlewood's 46-gap cap-ten model](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md) on the 3,5,7 wheel, with no supplied span. Read all 43 third-row entries; at most one report in the entire panel may be wrong. A supplementary report reads one named cell from the half-gap row, first or second absolute-difference row, or the prefix positions, at most once each. Recognize membership in the two-tape reference fiber, not which reference tape was given.

**Exact optimum:** seven supplementary reads with the mixed bank; eight if prefix positions cannot be read. Any single extra report family (half-gap row alone, first row alone, second row alone, or prefix positions alone), even read in full, is insufficient. For example, optimal mixed reports are
```
half-gap 45, first row 44, first row 18, half-gap 12,
half-gap 13, half-gap 3, prefix 41.
```
All subscripts are zero-based; the start at offset zero is not a prefix report. When positions are forbidden, replace prefix 41 with half-gaps 2 and 41.

## Certificate

Scan one half-gap at a time; values are from 1 through 5. A fourth half-gap closes one third-row report. Track the occupied residues simultaneously in each wheel and discard a branch as soon as it fills any of them. Also discard a branch when it has more than two third-row mismatches. This finds exactly 2, 7, 36 tapes at distance 0, 1, 2 respectively (5,436 accepted prefix nodes, including the initial and terminal nodes). Only these matter because two radius-one Hamming balls intersect iff their centers have distance at most two. Pair each of the 43 rivals with each of the two accepted tapes. For a pair at old distance d, its supplementary mismatch set must contain at least 3−d chosen addresses. Checking the advertised banks against all 86 obligations proves sufficiency.

For the lower bounds, remove redundant obligations when a subset requires at least as many reads. In the mixed case, five obligations with disjoint allowed-address sets demand 2,1,2,1,1 reports respectively. For lower rows only, disjoint sets give seven but do not by themselves exclude seven: branch on choosing the required number of addresses from a tightest unmet obligation. All 325 lower-row-only search calls with a budget of seven fail. The short independent replay below also checks that no single family can suffice. Combining reports from different lower rows can therefore replace reading the actual span, but not with just one stream of physical addresses.

The regimes should not be conflated: no faulty trusted information is assumed because no span is given. The test recognizes two fixed tapes in a congruence-admissible class, not their occurrence for consecutive primes.
```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292].map(v=>v/2);
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));const D=a=>diff(diff(diff(a)));const W=D(diff(O)),T=Array.from({length:1296},(_,i)=>D([i/216|0,(i/36|0)%6,(i/6|0)%6,i%6])[0]);

const leaves=[],g=[];
function walk(n,s,x,b3,b5,b7,hd){
 if(n===46){leaves.push([g.slice(),hd]);return;}
 for(let a=1;a<=5;a++){
  const h=hd+Number(n>=3&&T[x*6+a]!==W[n-3]);if(h>2)continue;
  const t=s+a,u=b3|1<<(t%3),v=b5|1<<(t%5),w=b7|1<<(t%7);
  if(u===7||v===31||w===127)continue;
  g.push(a);walk(n+1,t,(x*6+a)%216,u,v,w,h);g.pop();
 }
}
walk(0,0,0,1,1,1,0);
const check=x=>{if(!x)throw Error("certificate")};
check([0,1,2].map(h=>leaves.filter(e=>e[1]===h).length).join()==="2,7,36");
function panels(a){let p=0;return [a,diff(a),diff(diff(a)),a.map(v=>p+=2*v)];}
const C=[];
for(const [a,h] of leaves)if(h===0)for(const [b,k] of leaves)if(k){
 const A=panels(a),B=panels(b),v=[];
 for(let r=0;r<4;r++)for(let i=0;i<A[r].length;i++)if(A[r][i]!==B[r][i])v.push(r*50+i);
 C.push({r:3-k,a:v});
}
const W7=[45,94,68,12,13,3,191], W8=[45,94,68,12,13,3,2,41];
const works=B=>C.every(e=>e.a.filter(i=>B.includes(i)).length>=e.r);
check(works(W7)&&works(W8));
function restricted(t){
 const U=C.map(x=>({r:x.r,a:x.a.filter(j=>j/50<t)}));
 return U.filter((e,i)=>!U.some((f,j)=>i!==j&&f.r>=e.r&&f.a.every(v=>e.a.includes(v))&&(f.r>e.r||f.a.length<e.a.length||j<i)));
}
function go(F,k){
 if(!F.length)return true;if(k<=0)return false;
 F=F.slice().sort((a,b)=>(a.a.length-a.r)-(b.a.length-b.r)||a.a.length-b.a.length);
 const S=new Set;let lower=0;for(const e of F)if(e.a.every(i=>!S.has(i))){lower+=e.r;for(const i of e.a)S.add(i);}
 if(lower>k)return false;
 const {a,r}=F[0];if(r>k)return false;
 function choose(start,J){
  if(J.length===r)return go(F.flatMap(o=>{
   const need=o.r-J.filter(i=>o.a.includes(i)).length;
   return need>0?[{r:need,a:o.a.filter(i=>!J.includes(i))}]:[];
  }),k-r);
  for(let j=start;j<=a.length-r+J.length;j++)if(choose(j+1,[...J,a[j]]))return true;
  return false;
 }
 return choose(0,[]);
}
check(restricted(3).length===13&&restricted(4).length===14);
check(!go(restricted(3),7)&&!go(restricted(4),6));
for(const row of [0,1,2,3])check(C.some(o=>o.a.filter(j=>Math.floor(j/50)===row).length<o.r));
```
