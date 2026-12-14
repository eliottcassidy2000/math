# All equality patterns for the opposite-block Gilbreath parity bound

The [opposite-block Pascal bound](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) forces at least \(2^{\operatorname{popcount}(d)}\) odd cells at depth d between long enough opposite prime-ending blocks. We classify **all** equality patterns: a binary trie decides which residues can carry the minimal defects. This is not a statement that every admissible trie occurs on consecutive primes.

## Exact equality and its inverse

Let \(F(z)\in\mathbb F_2[z]\) have finite nonempty support and exact multiplicity d at \(z=1\). Write \(r=\lceil\log_2(d+1)\rceil\) (r=0 for d=0). Organize the exponents first by their lowest bit, then second-lowest, through the first r bits. Then \(F\) has the minimum \(2^{\operatorname{popcount}(d)}\) terms **if and only if**:

* At bit j, every occupied node splits into both children if bit j of d is 1.
* If bit j of d is 0, every occupied node chooses just one child, independently of the others.
* After r bits, each occupied node has exactly one exponent. Its higher bits are arbitrary.

In particular, no two minimal defects coincide modulo \(2^r\). The number of equality residue masks modulo \(2^r\), with the origin fixed, is
\[
 2^{\sum_{0\le j<r,\ \operatorname{bit}_j(d)=0}2^{\operatorname{popcount}(d\bmod 2^j)}}.
\]
At d=5 there are four masks: after splitting by parity, each of those two classes independently chooses its second bit, then both split at the third bit. At d=6 only the parity bit is free, so the four defects must fill one entire parity class modulo eight. At d=7 the eight defect residues must be **all different** modulo eight.

## Why zero bits cannot split at equality

Induct simultaneously on the equality criterion and the additional claim that an equality support is inclusion-minimal among nonempty supports **divisible by** \((1+z)^d\), with no requirement of exact multiplicity for the subsets. The base \(d=0\) is a monomial. Decompose \(F=U(z^2)+zV(z^2)=(U+V)(z^2)+(1+z)V(z^2)\). At \(z=1\) the two terms have even and odd valuation, so they cannot cancel their first nonzero terms.

For \(d=2e>0\), \(U+V\) has exact multiplicity e while V has multiplicity at least e. Equality in \(\operatorname{wt}(F)\ge\operatorname{wt}(U+V)\ge 2^{\operatorname{popcount}(e)}\) forces U and V disjoint. The support of V is then a subset of the extremal support of \(U+V\) and is divisible by \((1+z)^e\); the inductive inclusion-minimality forces V to be empty or all of \(U+V\). Thus precisely one parity is occupied. A subset of that one parity divisible at depth \(2e\) projects to a subset divisible at depth e, proving inclusion-minimality.

For \(d=2e+1\), U and V each have exact multiplicity e, and both must be extremal since their weights add. Conversely any two such extremizers combine to exact multiplicity \(2e+1\): their identical leading coefficients cancel in \(U+V\), leaving the first term of even valuation above \(2e+1\). For a putative nonempty subset divisible at depth \(2e+1\), each projected parity subset must be divisible at depth e, and by induction is empty or the entire corresponding equality support. Taking just one parity gives valuation \(2e\), so both must be taken. This finishes the induction and proves all higher-bit choices in the statement are free.

The classification is exact for general binary corridors as well. For any proposed equality polynomial write \(F=(1+z)^d A\), \(A(1)=1\), and form the power series \(B=A/(1+z)\). Its coefficient sequence is eventually constantly one. Pad on the left by zeros by multiplying by enough copies of z, and take enough right ones. This constructs opposite constant boundary blocks and the specified defect support up to the fixed conversion between forward and backward addresses. It does not construct prime positions.

## Replay on actual prime corridors

Sieve the consecutive odd primes up to 2,000,000. For a given d retain maximal runs of fixed ending modulo 4 with at least d+1 primes. When consecutive **retained** runs have opposite colors, use the last d+1 primes of the first through the first d+1 primes of the next, including the intervening primes. Count odd cells whose full depth-d inputs fit in that corridor. This sample contains exact minima at depths 0 through 6, and no equality at depth 7 in the 57 sampled corridors there. For d=5, one minimal corridor runs from 147,949 to 148,151, with zero-based odd-cell offsets \(\{0,3,4,7\}\). At d=6 the corridor 398,917 to 399,079 has offsets \(\{0,2,4,6\}\). The minimum in the sampled depth-seven corridors is 12, not a no-equality claim beyond this finite search or under different corridor selection.

\`\`\`js
const X=2000000, comp=new Uint8Array(X+1),p=[];
for(let i=2;i*i<=X;i++)if(!comp[i])for(let j=i*i;j<=X;j+=i)comp[j]=1;
for(let i=3;i<=X;i+=2)if(!comp[i])p.push(i);
const b=p.map(x=>(x>>1)&1),runs=[];
for(let i=0;i<p.length;){let j=i+1;while(j<p.length&&b[i]===b[j])j++;runs.push([i,j,b[i]]);i=j;}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const out=[];
for(let d=0;d<=7;d++){
 const m=d+1,mask=[];for(let a=0;a<=m;a++)if((a&m)===a)mask.push(a);
 let prev=null,number=0,eq=0,best=Infinity,first=null;
 for(const cur of runs){
  if(cur[1]-cur[0]<m)continue;
  if(prev&&prev[2]!==cur[2]){
   const s=prev[1]-m,t=cur[0]+m,v=[];
   for(let k=s;k+m<t;k++){let z=0;for(const a of mask)z^=b[k+a];if(z)v.push(k-s);}
   number++;best=Math.min(best,v.length);
   if(v.length===2**pop(d)){
    eq++;first??=[p[s],p[t-1],v];
    for(let j=0;(1<<j)<=d;j++){
     const nodes=new Map();
     for(const a of v){const key=a&((1<<j)-1);nodes.set(key,(nodes.get(key)??0)|(1<<((a>>j)&1)));}
     for(const k of nodes.values())if(((d>>j)&1)?k!==3:k===3)throw Error("trie");
    }
   }
  }
  prev=cur;
 }
 out.push([d,number,eq,best,first]);
}
if(out[5][4].join()!=="147949,148151,0,3,4,7"||
   out[6][4].join()!=="398917,399079,0,2,4,6"||
   out[7].slice(1,4).join()!=="57,0,12")throw Error("audit");
console.log(out);
\`\`\`

**Archive transfer.** The [Pascal downset read](https://github.com/eliottcassidy2000/abstract-structures/blob/71d916ebeeb9d9afc18ff9c10200e846fd8c5cbf/abstract-concepts/gilbreath-pascal-audit-generalized-weights.md) and the [dyadic edit decoder](https://github.com/eliottcassidy2000/math/commit/e9ca57768224425146e18ce703a136ab1c88ba2f) both use marked addresses and halving, but neither is a support classification for prime corridors. The [squarefree multiplicity/gate bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/51e7c2870c1c5496ec664f3df341da970d017df8/abstract-concepts/gilbreath-prime-row-odd-defects-short-intervals-corrected.md) count defects, not repair cost. Here the additional invariant is inclusion-minimality under divisibility. This concerns corridors away from the prime-3 apex as well as finite binary test words, with no iid assumption.
