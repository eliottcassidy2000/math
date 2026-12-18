# A 350-permutation carrier already supports all sufficiently large Fano scales

Following the [target-specific 490-row test on minimum-lift unions](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) and [single invariant seeds at scales 12 and 16](https://github.com/eliottcassidy2000/math/blob/0c9f2a7768158a8971ace5d8bd5fd9d37ce59efd/research/septenary39-target-specific-carrier-392-and-first-seed-twelve.md), allow a single invariant seed of scale 20. **Two supports of just 350 permutations** work for every sufficiently large integer scale, with repetitions, even requiring the order-seven symmetry. Among single fully Fano-invariant positive seeds through scale 20, 350 is the smallest size with this signed scale-one property. This does not improve the unrestricted *scale cutoff* of [three with odd-order symmetry](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md); it improves the size of the fixed carrier.

The seed multiplicities (orbit representative : multiplicity) on the first support are
```
2143576 : 6
1235476 : 1
1254637 : 1
1543276 : 2
1237654 : 2
1257634 : 2
1256437 : 3
1347562 : 3
1367452 : 4
```
On the second, replace 1347562 by 1347256. Each is a positive lift of 20D with 780 rows counted with multiplicity.

## Why the prime five must be checked as well

For the signed existence test, average over the order-seven subgroup, then use Bézout with the invariant scale-20 seed: 3·7−20=1. Thus there is a signed lift if and only if an orbit-constant signed lift exists on the same support. The quotient has 175 cell rows and 56 permutation-orbit columns on each 350-row carrier.

The target class modulo the supported **integer** columns has order dividing 20 because the positive seed gives 20D. Thus checking only powers of two can miss the order-five component. At 2 we use exact elimination through modulus 2^1024. At 5 the column rank and augmented rank both equal 53; this equals the rational rank, also read from the 2-adic diagonal. Thus the 5-pivot conditions are satisfied and the lattice has no 5-primary torsion on the support (the code checks directly to precision 1024 too). The determinant bound is the same at both primes: every column has norm at most 7√35<42, so a nonzero minor is smaller than 42^175<2^1024, and hence also less than 5^1024. The supported quotient has no other possible primary component for D. This proves the signed integral lift at scale one.

If x is the positive seed, z a signed order-seven lift of D on that support, and 0≤r<20, then Nx+rz is nonnegative for all sufficiently large N and transports (20N+r)D. The finite set of residues gives cofiniteness on those same 350 distinct permutations. It does not imply a nonnegative lift at scale one.

## Exact carrier census

Positive invariant seed scales ≤20 are 8,12,16,20 by the [invariant-scale classification](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md). At scale 8 every seed fails already mod 2. For 12,16,20 the smallest signed carriers and their counts are 410 (one), 392 (three), and 350 (two), respectively. The scale-12 test also includes its prime 3. Larger seed scales or non-invariant seed supports are not classified.

Replay: take the [Fano orbit compiler](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through construction of `keys`, then the [Singer orbit compiler and gauss](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) before its unions loop, omitting its `const R=out.solutions...` line. Append:
```js

function lifting(U,p,e){
 const P=BigInt(p);let q=P**BigInt(e);
 const mod=(x,m)=>{const n=x%m;return n<0n?n+m:n;};
 function inv(v,n){let a=v,b=n,x=1n,y=0n;while(b){let s=a/b;[a,b]=[b,a%b];[x,y]=[y,x-s*y];}return mod(x,n);}
 const H=U.map(i=>Array.from(X7[i][1],BigInt));H.push(d7.map(BigInt));const B=H.at(-1);
 let r=0,vals=[],v=0;
 for(;q>1n&&r<175&&r<U.length;){
  let i=-1,j=-1;
  outer:for(let k=r;k<U.length;k++)for(let l=r;l<175;l++)if(H[k][l]%P){j=k;i=l;break outer;}
  if(i<0){
   if(B.slice(r).some(z=>z%P))return {ok:false,at:v+1,vals};
   for(let k=r;k<H.length;k++)for(let l=r;l<175;l++)H[k][l]/=P;
   q/=P;v++;continue;
  }
  for(let k=r;k<H.length;k++)[H[k][r],H[k][i]]=[H[k][i],H[k][r]];
  [H[r],H[j]]=[H[j],H[r]];
  const u=inv(H[r][r],q);for(let l=r;l<175;l++)H[r][l]=mod(H[r][l]*u,q);
  for(let k=r+1;k<H.length;k++){const c=H[k][r];if(c)for(let l=r;l<175;l++)H[k][l]=mod(H[k][l]-c*H[r][l],q);}
  vals.push(v);r++;
 }
 return {ok:q===1n||B.slice(r).every(x=>x===0n),vals};
}
const out=[];
for(const [t,limit,p] of [[12,410,3],[16,392,2],[20,350,5]]){
 const S=liftCounts(keys.map(k=>reps.map(i=>C.get(k)[i])),reps.map(i=>t*desired[i])).solutions, M=new Map();
 for(const sol of S){const U=[...new Set(sol.flatMap(([i])=>GA.map(g=>orbit7[lookup.get(act([...keys[i]].map(Number),g).join(""))])))].sort((a,b)=>a-b);
 const n=U.reduce((z,i)=>z+X7[i][0],0);if(n<=limit&&!M.has(U.join()))M.set(U.join(),{n,U,sol});}
 let good=[];
 for(const {n,U,sol} of M.values())if(gauss(U,8).ok&&gauss(U,1024).ok){
  if(p===2||lifting(U,p,1024).ok)good.push({n,sol:sol.map(([i,w])=>[keys[i],w]),rank:gauss(U,8).val.length});
 }
 out.push([t,M.size,good]);
}
if(JSON.stringify(out.map(([t,k,G])=>[t,k,G.map(x=>[x.n,x.rank])]))!=='[[12,150,[[410,60]]],[16,250,[[392,54],[392,57],[392,57]]],[20,132,[[350,53],[350,53]]]]')throw Error('carrier census');

```
