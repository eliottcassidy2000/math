# Length 72 at ceiling 71: all optimal prime banks

The [sharp-ceiling length-72 replay](https://github.com/eliottcassidy2000/math/blob/219c732aa8bad022c0f6ce8e22df840646080876/research/gauss-collatz-length72-veto-sharp-71-common-exponent-ceiling.md) exhibits an inclusion-minimal five-prime bank for the even phase. For the same hard tape and projected Pell base, the even side actually needs **four** primes, uniquely **{13,29,59,71}**. The two branches together need **five**. These are all the optimal fixed banks with primes at most 71:
```
{7,13,29,59,71},  {13,29,31,59,71},  {13,41,43,59,71}.
```
All statements are about prime-field square flags, not odd prime powers, exact-rung constraints, or the whole-ascent length cutoff.

## Seven rejection clauses

Fix a base class e=r+Mz. At prime p let d_p be the projective Pell period. The reader depends on z modulo k_p=d_p/gcd(d_p,M). Keep z modulo the lcm of gcd(k_p,k_q) over the other primes q. For each projected residue, mark whether at least one lift at p passes. The 18 readers through 71 now use a common reduced modulus **385**, for each of eight base classes.

This is exact for any subbank. A common exponent supplies a common reduced address. Conversely choose any passing lift for each selected prime over that address. All pairwise gcds divide the retained moduli, so CRT gives one z that lifts every selection, and e=r+Mz stays in the named base class. Dropping a reader does not change this reasoning.

For each reduced address record which readers reject it. A veto bank must meet every rejection set. Of 3,080 addresses, there are 152 distinct sets; only seven are inclusion-minimal:
```
{13}, {59}, {71},
{29,41}, {29,43}, {7,31,41}, {7,31,43}.
```
Thus 13,59,71 are mandatory. The remaining constraints require either both 41 and 43, or 29 and one of 7 and 31. On the even branch only the first five clauses remain, giving the unique four-read optimum. This transfers the [shared exterior quota calculation](https://github.com/eliottcassidy2000/math/blob/2038f12b741089d1d99fb7093b17084d215623d8/research/erdos600-omitted-cross-all-capacities-compressed-hall.md) from common board cells to exact Pell addresses.

## Replay

Load the linked length-72 replay through construction of `bs`, omitting its final driver. Then run:

```js
const tape=[4,72,48,"-306268680271111559090901","001110101111111000101101101101100011011111001110111111100010111111101011",7,"2281197858113038187080539","-864633781809219128134428"];
const [F,A,B,ph]=v_classes(tape),base=getJoint(ph),readers=bs.filter(t=>t[0]<=71);
const L=(a,b)=>a/gd(a,b)*b;
function census(parity){
 const masks=new Set;
 for(const [r,M] of base){
  if(parity>=0&&Number(r%2n)!==parity)continue;
  const t=readers.map(([p,Q,d,D,V,sq])=>{
   const k=Number(D/v_gcd(M,D)),a=Number(v_mod(A*F,Q)),b=Number(v_mod(B*F,Q));
   return [k,Array.from({length:k},(_,j)=>sq[(a*V[Number(v_mod(r+M*BigInt(j),D))]+b)%p])];
  });
  const s=t.map(([k],i)=>t.reduce((z,[l],j)=>j===i?z:L(z,gd(k,l)),1));
  const N=s.reduce(L,1);if(N!==385)throw Error('shared clock');
  const P=t.map(([k,w],i)=>{const v=new Uint8Array(s[i]);for(let j=0;j<k;j++)if(w[j])v[j%s[i]]=1;return v;});
  for(let z=0;z<N;z++)masks.add(P.reduce((m,v,i)=>m|(v[z%v.length]?0:1<<i),0));
 }
 const C=[...masks].filter(a=>![...masks].some(b=>a!==b&&(a&b)===b));
 return [masks.size,C.map(a=>readers.filter((_,i)=>a>>i&1).map(q=>q[0]))];
}
const u=census(-1),v=census(0);
if(base.length!==8||u[0]!==152||v[0]!==76)throw Error('distinct masks');
const want=[[13],[59],[71],[29,41],[29,43],[7,31,41],[7,31,43]];
const norm=x=>x.map(a=>a.join()).sort().join(';');
if(norm(u[1])!==norm(want)||norm(v[1])!==norm(want.slice(0,5)))throw Error('minimal clauses');
```
