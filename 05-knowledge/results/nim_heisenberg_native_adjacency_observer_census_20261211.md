# Four reads per tick for a native 27-vertex Nim-word clock

**Result.** On the Heisenberg group of order 27, use the Cayley tournament’s actual binary adjacency as the clock on field words: at every tick a vertex XORs the words at its out-neighbors. The best skew connection sets need **four fixed observers**, not the [three possible with a freely designed equivariant update](./riemann_nim_nonabelian_tournament_translation_observer_bound_20261211.md). Four actual vertex reads reconstruct every initial word in the minimum **seven ticks**. Across the 8,192 labelled skew connection sets, the optimal number of unrestricted linear observers is 4, 7, 10 or 13, with counts 2,304, 4,032, 1,440 and 416, respectively. This counts choices of connection set, not isomorphism classes.

## A collision forced by the tournament update

Let G be an odd-order group and S contain exactly one representative of each inverse pair of nonidentity elements. Put a = ∑(s in S) s in the characteristic-two group algebra. For a nontrivial linear character χ of order three, each χ(s) lies in F4 and squaring gives χ(s⁻¹). Thus the adjacency eigenvalue λχ = χ(a) satisfies

    λχ² + λχ = ∑(g ≠ 1) χ(g) = 1.

The two characters in each pair χ,χ⁻¹ give the two different roots ω,ω². Consequently the order-three characters alone force at least (3^r−1)/2 simultaneous field-word observers, where r is the dimension of the elementary abelian 3-quotient. For the Heisenberg group r=2, so each of ω and ω² already has multiplicity four. This applies over the width-four Nim field F16, and over any characteristic-two field by extending scalars (ranks are unchanged). It is independent of where the observers are placed. The trivial character contributes eigenvalue 13 mod 2 = 1.

For clarity about the observer formula: over any field, the minimum number of linear reads for one fixed finite-dimensional clock A is the largest geometric multiplicity after scalar extension to an algebraic closure. Necessity is injectivity on each eigenspace, as in [Hautus’s criterion](https://research.tue.nl/en/publications/controllability-and-observability-conditions-of-linear-autonomous/). For sufficiency over the original field, the invariant-factor decomposition of the dual operator gives exactly that many cyclic chains: the number of nonconstant invariant factors equals the maximum eigenspace dimension in the algebraic closure. Taking one cyclic generator per chain gives the reads.

## A four-vertex certificate and the complete census

Use coordinates (x,y,z) in F3³ and multiplication (x+a,y+b,z+c+xb). From the lexicographic inverse-pair selector (first nonzero coordinate one), reverse just the pairs represented by **(0,1,0), (1,0,0), (1,1,0)**. Read the vertices **(0,0,0), (0,1,0), (0,2,0), (1,0,1)** at times 0 through 6. The chronological binary ranks are 4, 8, 12, 16, 20, 24, 27. The replay below is a certificate over F2 and therefore over arbitrary characteristic-two field words. Six rounds could give only 24 scalar equations. The same adjacency is invertible (binary rank 27); thus time 0 can equally well be replaced by a one-tick delay.

The census only requires a 3-by-3 matrix per selector. In the two dimension-three irreps, the blocks are M and its F4 Frobenius conjugate M̄, each repeated three times. In the basis e_j, the matrices used to form M are ω^z Q^y P^x with P e_j=e_(j−1) and Q e_j=ω^j e_j. These and the nine linear characters exhaust the irreps by degrees squared. The dual of the irrep for M is the irrep for M̄, and a+a* is the sum of all nonidentity group elements, where * inverts group elements. The sum over the whole group vanishes on the nontrivial irrep, so the characteristic polynomials satisfy f̄(X)=f(X+1).

No eigenvalue outside F4 occurs in both 3-by-3 blocks. Otherwise its common irreducible factor of degree 2 or 3 would be unique in each polynomial and fixed by Frobenius. An irreducible quadratic over F2 splits over F4, and a shared cubic would force f=f̄=f(X+1), impossible for a monic cubic (the X² coefficient changes by 1). Each such off-field root is simple in its own block, so gives only three copies. Writing n(λ)=nullity(M−λI), the geometric multiplicities at 0,1,ω,ω² are therefore exactly

    (0,1,4,4)[λ] + 3(n(λ)+n(λ²)).

Taking the maximum gives the census. As a cross-check, the replay also logs the 2,304 singular adjacencies: their M has both 0 and 1 as simple eigenvalues and precisely one of ω,ω². Neither the census nor the witness allows relabelling-dependent reconstruction of an unmarked tournament. The graph supplies this CA update, but the 27 stored symbols are independent field words, not edge data or runs of ordinary Nim.

## Exact replay

```js
const answer = (function(){
const mul=(a,b)=>{let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&4)a^=7;}return v;};
const pow=[1,2,3], V=Array.from({length:27},(_,i)=>[(i/9)|0,((i/3)|0)%3,i%3]);
const S=V.filter(x=>x.find(Boolean)===1), inv=([x,y,z])=>[(3-x)%3,(3-y)%3,(9-z+x*y)%3];
const mat=([x,y,z],k)=>Array.from({length:9},(_,t)=>{const i=(t/3)|0,j=t%3;return i===(j+3-x)%3?pow[k*(z+y*i)%3]:0;});
function nullity(A,l){A=A.slice();for(let i=0;i<3;i++) A[4*i]^=l;let r=0;
 for(let j=0;j<3;j++){let i=r;while(i<3&&!A[3*i+j])i++;if(i===3)continue;
 for(let t=0;t<3;t++)[A[r*3+t],A[i*3+t]]=[A[i*3+t],A[r*3+t]];
 for(let h=r+1;h<3;h++){let c=A[h*3+j],d=A[r*3+j];for(let t=j;t<3;t++)A[h*3+t]=mul(d,A[h*3+t])^mul(c,A[r*3+t]);}r++;}return 3-r;}
const hist={}, examples={}, singular={};
for(let m=0;m<8192;m++){
 const M=Array(9).fill(0);S.forEach((s,i)=>mat(m>>i&1?inv(s):s,1).forEach((v,j)=>M[j]^=v));
 const n=Array.from({length:4},(_,l)=>nullity(M,l));
 if(n[0]||n[1])singular[n.join(",")]=(singular[n.join(",")]??0)+1; const f=[0,1,2,3].map((l)=>[0,1,4,4][l]+3*(n[l]+n[mul(l,l)]));
 const mx=Math.max(3,...f);hist[mx]=(hist[mx]??0)+1;
 if(!examples[mx])examples[mx]={m,M,n,f}; 
}
const orient=S.map((s,i)=>146>>i&1?inv(s):s);
const idx=([x,y,z])=>9*x+3*y+z;
const adj=V.map(([x,y,z])=>orient.reduce((v,[a,b,c])=>v^(1<<idx([(a+x)%3,(b+y)%3,(c+z+x*b)%3])),0));
function step(b){let o=0;for(let i=0;i<27;i++)if(b>>i&1)o^=adj[i];return o;}
const clocks=V.map((_,i)=>{let b=1<<i;return Array.from({length:7},()=>{const v=b;b=step(b);return v;});});
function rank(arr){const p=Array(27).fill(0);let n=0;for(let a of arr){while(a){const i=31-Math.clz32(a);if(!p[i]){p[i]=a;n++;break;}a^=p[i];}}return n;}
let best;
outer:for(let a=1;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++){
const vs=[0,a,b,c];if(rank(vs.flatMap(x=>clocks[x]))!==27) continue;
best={vs,ranks:Array.from({length:7},(_,i)=>rank(vs.flatMap(x=>clocks[x].slice(0,i+1))))};break outer;}
return {hist,examples,singular,best,flips:S.filter((_,i)=>146>>i&1),adjRank:rank(adj)};
})();
const ok = (a,b) => JSON.stringify(a) === JSON.stringify(b);
if (!ok(answer.hist, {4:2304,7:4032,10:1440,13:416}) ||
    !ok(answer.best, {vs:[0,3,6,10],ranks:[4,8,12,16,20,24,27]}) ||
    answer.adjRank !== 27) throw Error("unexpected result");
console.log(answer);
```
