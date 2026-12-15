# Exact arbitrary-width Pascal rank for Gilbreath terminal ties

[Nemenyi's signed terminal tie audit](https://github.com/eliottcassidy2000/math/blob/5938fb27bb69a819a250624fb21959bcda52a0f5/research/nemenyi_gilbreath_pascal_rank_joint_terminal_ties_20261215.md) certifies that supplied signs and a batch of ties determine the last r input labels if the r-column Pascal read has full binary rank. For a power-of-two r it suffices to count the distinct depth residues. Here is an exact residue-only rank algorithm, with no Gaussian elimination, for **every** r. The modular Pascal claim holds for any prime; the application to signed integer ties uses p=2.

## Divide by the highest power

Let D be the set of marked depths. Fix a prime p. For r>0 write r=qB+a, where B=p^b is the greatest power ≤r and 0≤a<B. Group the depth marks d by their low part u=d mod B. Let m_u be the number of distinct next digits floor(d/B) mod p in that group, and let E={u:m_u>q}. Then the exact rank of (binom(d,j) mod p) for d∈D, 0≤j<r is
```
rank_p(D,r) = Σ_u min(q,m_u) + rank_p(E,a),   rank_p(D,0)=0.
```
In particular, full rank occurs exactly when **every** low residue has at least q distinct high digits and the surviving groups E pass the same test for the remainder a. In binary there is just one complete block: a low residue pays once when present and recurses only when both high bits were seen. For r=6, depths {0,1,2,3,4,7} pass: the doubled low residues 0 and 3 have different parity. Swapping 7 for 6 leaves six distinct rows but fails, because doubled residues 0 and 2 have the same parity.

**Proof.** The coefficient identity from (1+z)^B=1+z^B gives binom(d,j)=binom(u,j mod B) binom(v,floor(j/B)) modulo p, where v=floor(d/B) mod p. The first q complete column blocks, after the invertible lower Pascal change of basis on the B low residues, give independent polynomial reads of all degrees <q in v for each u. On a group with m_u distinct v they contribute min(q,m_u) by Vandermonde. The incomplete last block has entries binom(u,i) binom(v,q), i<a. Modulo the complete-block evaluations, binom(v,q) vanishes as a class if m_u≤q; otherwise it contributes one nonzero dimension in that group, because it has degree q<p with invertible leading coefficient. Choices in different groups have disjoint row support. The remaining rank is therefore exactly the stated Pascal rank on E. For constructive row selection, keep any min(q,m_u) rows in each low group and retain one extra distinct next digit in groups chosen by recursive selection. This builds a full-rank minor. With dictionaries for the digit groups, each stage scans the remaining marks once and there are at most 1+floor(log_p r) stages.

For actual Gilbreath signs, the integer coefficients reduce to Pascal rows mod 2 independently of the supplied signs. A full binary minor thus pins the labelled suffix. Failure of this screen still allows an even nonzero integer minor, and the procedure takes the positions of ties and comparison signs as input. It does not predict them.

## Real-prime replay

All eligible prefixes through 224743, keeping the true five-label seed fixed and counting ties on just the last edge, give:

| Width | Passed | Eligible | First passing last prime |
|---:|---:|---:|---:|
| 3 | 19992 | 19994 | 19 |
| 5 | 19983 | 19992 | 29 |
| 6 | 19980 | 19991 | 43 |
| 7 | 19978 | 19990 | 43 |
| 12 | 19951 | 19985 | 163 |
| 24 | 19889 | 19973 | 379 |
| 48 | 19753 | 19949 | 887 |
| 60 | 19688 | 19937 | 1297 |
| 63 | 19646 | 19934 | 1297 |

The [Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) supplies the digit-based rank test; the [Ostrowski cover ladder](https://github.com/eliottcassidy2000/math/blob/61d507d4d28b2d03b9aa93b1b8ac8f1095caec39/07-reflections/the-covering-min-is-an-ostrowski-ladder-and-the-ap-and-deep-well-are-its-ends.md) is a separate example of peeling complete digit blocks before the remainder; and the [joint Witt mark lattice](https://github.com/eliottcassidy2000/math/blob/d8e619ae33caf1ac14a662ebbff2fd1ddc785683/research/ramanujan_witt_joint_mark_lattice_smith_20261215.md) is a second setting where named marginal reads do not account for the whole joint rank. None of these transfers a proof of Gilbreath.

JavaScript replay includes 12,000 direct rank comparisons at p=2,3,5,7 and the prime census.

```js
function pascalRank(ds,r,p){
 if(!r||!ds.length)return 0;
 let B=1;while(B*p<=r)B*=p;
 let q=Math.floor(r/B),a=r-q*B;
 const G=new Map();
 for(const d of ds){const u=d%B,v=Math.floor(d/B)%p;if(!G.has(u))G.set(u,new Set());G.get(u).add(v);}
 let ans=0,more=[];
 for(const [u,V] of G){ans+=Math.min(q,V.size);if(V.size>q)more.push(u);}
 return ans+pascalRank(more,a,p);
}
function bin(n,j,p){let a=1;while(j||n){const x=n%p,y=j%p;if(y>x)return 0;let v=1;for(let i=1;i<=y;i++)v=v*(x-i+1)/i;a=a*v%p;n=Math.floor(n/p);j=Math.floor(j/p);}return a;}
function brute(ds,r,p){let M=ds.map(d=>Array.from({length:r},(_,j)=>bin(d,j,p))),a=0;for(let j=0;j<r;j++){const t=M.findIndex((u,i)=>i>=a&&u[j]);if(t<0)continue;[M[t],M[a]]=[M[a],M[t]];for(let i=a+1;i<M.length;i++)if(M[i][j])for(let k=r-1;k>=j;k--)M[i][k]=((M[i][k]*M[a][j]-M[a][k]*M[i][j])%p+p)%p;a++;}return a;}
let seed=12345,rand=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m);
let checks=0;for(const p of [2,3,5,7])for(let i=0;i<3000;i++){let ds=Array.from({length:rand(29)},()=>rand(300)),r=1+rand(40);if(pascalRank(ds,r,p)!==brute(ds,r,p))throw Error("rank");checks++;}
console.log({checks});
const P=[], A=new Uint8Array(250000), cap=20000;
for(let p=2;p<A.length;p++)if(!A[p]){P.push(p);for(let j=p*p;j<A.length;j+=p)A[j]=1;}
const row=new Int32Array(cap+1), widths=[3,5,6,7,12,24,48,60,63], passes=widths.map(()=>0),eligible=passes.slice(),first=passes.slice();
for(let n=0;n<=cap;n++){let x=P[n],y=row[0];row[0]=x;let a=0,b=0;for(let d=1;d<=n;d++){let next=row[d];x=Math.abs(x-y);if(!x){if(d&32)b|=1<<(d&31);else a|=1<<(d&31);}row[d]=x;y=next;}
 const D=[];for(let i=0;i<32;i++){if((a>>>i)&1)D.push(i);if((b>>>i)&1)D.push(i+32);}
 widths.forEach((r,i)=>{if(n<r+4)return;eligible[i]++;if(pascalRank(D,r,2)===r){passes[i]++;if(!first[i])first[i]=P[n];}});
}
console.log({last:P[cap],widths,passes,eligible,first});
```
