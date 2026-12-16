# Two erased Moore rows: the nonsplit Smith read at 2 and 7

The [3- and 5-primary calculation](https://github.com/eliottcassidy2000/math/blob/da46d2555da2d02f3b5c93744c1b81bc481f7d4f/research/heraclitus_moore57_two_erased_rows_recover_matching_cycles_20261216.md) uses the marked projector block
```
K = [[63I, 8P−I], [8P^−1−I, 63I]],
```
where P is the direct permutation of two marked rows. At 2 and 7 one cannot split off the all-ones direction integrally, since there are 56 columns. We compute **the restriction as an endomorphism of the sum-zero lattice in each row**, not the bilinear form in a nonunimodular basis. It is also not the cokernel of the compressed adjacency matrix. Compare [the current Moore matching search](https://arxiv.org/abs/2610.04815). Results apply to a hypothetical degree-57 chart; the cycle calculations themselves hold for any permutation of 56 sites.

## Binary answer

List the following nonunit depths for H=488I+P+P^−1, one contribution per cycle of length l:
- odd l: one depth 1;
- l≡2 mod 4: two depths 1;
- 4 divides l: two depths v₂(l)+2.

Decrease the **smallest listed depth** by one, dropping it if it becomes zero. Pad the remaining list with zeroes to length 55, add three to all 55 entries, and add 55 unit slots. This is the exact binary Smith list of the contrast endomorphism K.

Proof: 63 is a unit, so the Schur complement is (8/63)H, including on the contrast lattice. A cycle's inhomogeneous recurrence has unit neighbor coefficients and leaves the transfer matrix M^l−I with M=[[-488,−1],[1,0]], plus unit slots (l=1,2 give the same nonzero depths by direct calculation). For odd l, M^l−I has rank one modulo 2, and determinant 2−trace(M^l) with valuation 1: modulo 8 M²=−I and all odd powers have trace zero. For l≡2 mod 4 the block is 2 times a unit matrix. Finally M⁴−I=(M²−I)(−488M) is 16 times a unit matrix. Raising a matrix I+2^a U, a≥2 and U invertible mod 2, to a power m adds v₂(m) to this uniform depth, by successive squaring and the odd geometric sum. This proves the listed full-cycle profile.

Sum of coordinates gives the quotient scalar 490. The restriction's cokernel is the kernel of the total-sum map coker(H)→Z₂/(490)=F₂ by the snake lemma, as 490 is injective on Z₂. The sum map is nonzero on each cycle's cokernel because a single target coordinate has sum one. Within a cycle all its nonunit factors have equal depth. A generator in a cycle of smallest positive depth can therefore be chosen to map to one. Every generator of equal or greater order can be adjusted by this generator to map to zero without changing the direct product. Taking the kernel shortens exactly that smallest factor; multiply by 8 only *after* taking the contrast restriction.

## The 7-adic answer

Each cycle contributes two depths 1+v₇(l). Shorten **both factors from one cycle of smallest depth** by one. Drop zero entries and pad to 110 slots with units. This is the 7-adic contrast list.

Proof: use the unit recurrence of the linked calculation, with T=[[8,63],[−63,−496]]. Here T−I=7U with U invertible mod 7, since det(T−I)=490 has valuation two. The normalized geometric sum is a unit, adding v₇(l) uniformly to the two factors of T^l−I. The total-sum quotient map for K has block [[63,7],[7,63]]=7 times a 7-adic unit matrix. The snake lemma identifies the contrast cokernel with the kernel of the summation map to F₇². On *each* cycle the summation of the two row coordinates is surjective onto F₇², so two generators from a shallowest cycle can be chosen to account for both coordinates. Clear the others by these two and shorten both. This makes no integral choice of a constant-direction splitting.

## A hostile example, and replay

Even all four of these prime profiles (2,3,5,7) fail to reconstruct the full cycle type. The derangement types (9,47) and (13,43) have the same lists: both have two odd cycles, neither length in either type is divisible by 5 or 7, and odd cycles are invisible to the 3-primary test. The rational spectrum of the erased-row complement separates them; this is an observer counterexample, not an assertion that either type occurs in an actual Moore graph.

The following exact local elimination checks 28 size-56 permutations at both primes. It works directly on the basis e_i−e_last of each row, with modular arithmetic retaining twelve digits. All formula exponents tested are below that cap.
```js
function check(lens,p){
 const n=lens.reduce((s,x)=>s+x,0),nodes=[],N=2*(n-1),P=[];
 for(const l of lens){let a=P.length;for(let i=0;i<l;i++)P.push(a+(i+1)%l);}
 const H=Array.from({length:2*n},()=>Array(2*n).fill(0n));
 for(let i=0;i<n;i++){H[i][i]=H[i+n][i+n]=63n;H[P[i]][i+n]+=8n;H[i+n][P[i]]+=8n;H[i][i+n]-=1n;H[i+n][i]-=1n;}
 for(let i=0;i<n-1;i++)nodes.push(i);for(let i=0;i<n-1;i++)nodes.push(n+i);
 let l=12,prime=BigInt(p),m=prime**BigInt(l),mod=x=>(x%m+m)%m;
 let A=nodes.map(i=>nodes.map(j=>mod(H[i][j]-H[i][j<n?n-1:2*n-1])));
 let val=x=>{if(!x)return l;let a=0;while(x%prime===0n){x/=prime;a++;}return a;};
 function inv(x,q){let a=x,b=q,s=1n,t=0n;while(b){let u=a/b;[a,b]=[b,a% b];[s,t]=[t,s-u*t];}return s;}
 let got=[];for(let k=0;k<N;k++){let best=l,ii=k,jj=k;for(let i=k;i<N&&best;i++)for(let j=k;j<N&&best;j++){const v=val(A[i][j]);if(v<best){best=v;ii=i;jj=j;}}got.push(best);if(best===l)continue;
 [A[k],A[ii]]=[A[ii],A[k]];for(let i=k;i<N;i++)[A[i][k],A[i][jj]]=[A[i][jj],A[i][k]];
 let q=prime**BigInt(best),u=inv(A[k][k]/q,m/q);for(let i=k+1;i<N;i++){let a=mod((A[i][k]/q)*u);if(a)for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-a*A[k][j]);}
 }
 const vp=(l,p)=>{let v=0;while(l%p===0){v++;l/=p;}return v;};
 let h=lens.flatMap(l=>p===7?[1+vp(l,7),1+vp(l,7)]:l%2?[1]:l%4?[1,1]:[vp(l,2)+2,vp(l,2)+2]).sort((a,b)=>a-b);
 h[0]--;if(p===7)h[1]--;h=h.filter(v=>v>0);let expected=p===7?Array(N-h.length).fill(0).concat(h):Array(n-1).fill(0).concat(Array(n-1-h.length).fill(3),h.map(v=>v+3));
 if(got.join()!=expected.join())throw Error(JSON.stringify({lens,p,got,expected}));
}
const cases=[[56],[28,28],[14,42],[7,49],[8,48],[1,55],[4,52],[6,50],Array(28).fill(2),Array(8).fill(7),Array(56).fill(1),[1,3,8,12,32]];
let s=3;for(let k=0;k<16;k++){let n=56,a=[];while(n){s=(Math.imul(1664525,s)+1013904223)>>>0;let l=1+s%n;a.push(l);n-=l;}cases.push(a);}
for(const a of cases)for(const p of [2,7])check(a,p);console.log(cases.length*2);
```
