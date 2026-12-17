# Complete 5-adic endpoint screen for the 20-odd cooling tapes

The [one-step parent veto](https://github.com/eliottcassidy2000/math/blob/35ea78e5d14c89c2e6a0a9fa2e4f42aab1936d76/research/littlewood-collatz-twenty-odd-penultimate-parent-sharp-five-adic-veto.md) does not propagate as a blanket veto. It becomes a five-state terminal filter. At the marked cooling landing y=0 mod 5, and a fresh first odd inverse lands at 3. The inverse letters are E(r)=2r and O(r)=4r+3 mod 5. On the suffix OEO, the output of incoming residue r is 2r+2. So the suffix has a square output exactly at incoming residues **1,2,4**, subject separately to its legality mod 9. The latter is r=2 mod 9 when the actual incoming integer (rather than its mod-5 residue) is used. The CRT clocks do not replace one another.

On the 124 candidate words through 28 in the [complete marked length-29 search](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), mod 5 keeps 81. The filter modulo 25 keeps 74, modulo 125 keeps 72, and **625 keeps 71, exactly the infinite 5-adic answer**. Among words ending OEO, 19 pass mod 5 and 15 pass at every 5-adic level. This is a local filter on the earlier finite list, not a replacement for its Pell proof. Its length-27 marked phase obstruction survives this filter. The sharpness witness for the modulus is the 28-letter word `O E O^20 E E O O E O`, which passes mod 125 but fails mod 625.

## Why a single valuation suffices

Write the square chord as D u=4c²+5, D=5δ, δ=698195741, and c=5t. Then u=(1+20t²)/δ. Represent a candidate endpoint by z=(A u+C)/Q−1, using the same u; all A are 5-units and Q is a power of 3. As in [Tao's affine coding of Syracuse iterates](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/1008CC2DF91AF87F66D190C5E01C907F/S2050508622000087a.pdf/almost_all_orbits_of_the_collatz_map_attain_almost_bounded_values.pdf#page=4), composing marked moves carries their offsets as well as their multipliers. Here composition is in the inverse direction and is used to impose a local endpoint square, not as a claim about the distribution of orbits.

Set a=A+δ(C−Q), b=4A and q=δQ, so z=(a+5bt²)/q. If a=0 the local square is possible at t=0. Otherwise put h=v₅(a), a*=a/5^h.

* If h is even, a square is possible exactly if a*/q is a square unit mod 5. The two summands have valuations of opposite parity, so they cannot cancel. Take t sufficiently divisible by 5 for sufficiency.
* If h is odd, a square is possible exactly if −a*/b is a square unit mod 5. Without cancellation every possible nonzero valuation is odd; for cancellation t=5^((h−1)/2)s and s²≡−a*/b mod 5. For sufficiency lift either nonzero root by Hensel and get z=0, or choose nearby t giving a nonzero square.

In a rejected class the obstruction is already visible mod 5^(h+1). In this ledger the histogram of h=0,1,2,3 is 101,18,4,1. In the sharp h=3 rejected row, −a*/b=3 mod 5; t=0 gives a zero residue mod 125 but no choice lifts to a square mod 625.

## The attaining 29-word still passes, but not freely

For the known 29-word the endpoint is z=(2^27 u−693)/243. This has h=1 and the cancellation gate becomes t²=1 mod 5, i.e. **c≡±5 mod 25**. After that gate z/25 is Haar-uniform in Z₅ on each of the two accepted t-cylinders: write t=s+5r around the corresponding simple root s, so the normalized map is a unit times r(2s+5r), a bijection mod every power of 5. Squares in Z₅ have mass 5/12, from the geometric sum over even valuations. Therefore the raw Haar pass fraction is **(2/5)(5/12)=1/6**. This is per word and before imposing the integer Pell ray, not a frequency on that ray or a factor to multiply across unions of tapes.

## Replay
```js
const mod=(a,p)=>(a%p+p)%p, sq=(a,p)=>{const z=new Set;for(let x=0n;x<p;x++)z.add(x*x%p);return z;};
const U=2n**20n,D=4n*U+3n**20n,d=D/5n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv5=x=>BigInt([0,1,3,2,4][Number(mod(x,5n))]);
const unit=x=>[1n,4n].includes(mod(x,5n));
const P=[5n,25n,125n,625n], sets=P.map(p=>sq(1n,p));
let ct=0,L=P.map(()=>0),O=P.map(()=>0),V=[0,0,0,0],exact=0,sh=[];
function audit(A,C,Q,h,b,w){
 if(C%gcd(A,Q))return;
 if(b&&(A<U*Q||A+C<U*Q)){
  ct++;const a=A+d*(C-Q),B=4n*A,q=d*Q;let k=0,t=a;
  if(!t)throw Error("zero row unexpected");
  while(t%5n===0n){k++;t/=5n;} V[k]++;
  const ok=k%2?unit(-t*inv5(B)):unit(t*inv5(q));
  if(ok)exact++;
  for(let j=0;j<P.length;j++){
   const p=P[j],S=sets[j];
   const iq=invMod(q,p);const hit=[...S].some(t2=>S.has(mod((a+5n*B*t2)*iq,p)));
   if(hit){L[j]++;if(w.endsWith("OEO"))O[j]++;}
   if(j===3&&hit!==ok)throw Error("valuation screen");
  }
  if(!ok&&k===3)sh.push(w);
 }
 if(h===26)return;
 audit(2n*A,2n*C,3n*Q,h+1,b,w+"O");
 if(b<3)audit(2n*A,2n*C-Q,Q,h+1,b+1,w+"E");
}
function invMod(q,p){let a=mod(q,p);for(let j=1n;j<p;j++)if(a*j%p===1n)return j;throw Error("nonunit");}
audit(3n**19n,0n,1n,0,0,"OE");
if(ct!==124||String(L)!=="81,74,72,71"||String(O)!=="19,16,16,15"||String(V)!=="101,18,4,1"||exact!==71||String(sh)!=="OE"+"O".repeat(20)+"EEOOEO")throw Error("ledger");
```
