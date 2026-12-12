# The physical Rule 30 Smith clock remembers its endpoints

Use the available doubling anchors of the [raw single-seed rim clock](https://github.com/eliottcassidy2000/math/commit/49516a0f5c8d9e9fc61b606912cf907bfc28b9c3), with m anchors and P=2^m. For i≥2 let H_i(t) be the half-period sum of its signed rim reading. The [two-endpoint identity](https://github.com/eliottcassidy2000/math/commit/544aed9b076002c43f8b8bd792bd37d7767c8ead) says the marked block direction, after removing the known common scalar, is
```
G_i(a,b)=H_i(a)+H_i(b),   H_i(t+2^(i−1))=−H_i(t),
H_i(t+1)−H_i(t)=−2 z_i(t),   z_i(t)∈{−1,1}.
```
Here b−a is even for the physical chart. These are marked border observations; no claim is made that the unmarked Smith list contains them, or that there are infinitely many doubling anchors.

**Two adjacent snapshots at complete blocks recover the start phase modulo P at every odd modulus. Two are necessary in the worst case.** At nonzero remainders there is another inverse: in characteristic zero a single scalar functional, read as a full shift trace, recovers the unordered endpoint pair; its fundamental period modulo any odd integer is P except at the antipodal remainder, where it is P/2.

## Two complete-block snapshots, exact over odd moduli

At a complete block a=b, the normalized marked vector is 2H(a), and 2 is invertible modulo any odd M≥3. The next starting phase supplies 2H(a+1). For the first nonconstant anchor i=2 (physical rim depth 3), the signed half-sums modulo the four phases are (0,2,0,−2). Their ordered adjacent pairs distinguish all four phases over every such M.

Now suppose a is known modulo 2^(i−1). Its two possible lifts give a pair of H_i-values (at a and a+1) differing by overall sign. They cannot be identical mod M: equality to the negative would force both to vanish, contradicting the consecutive difference ±2. This gives a triangular binary decoder up to m. One snapshot can fail at every available m≥2: H_m is even-valued, flips sign after a half-period, and moves only by steps ±2, so has a zero. At a zero, the phases a and a+P/2 have exactly the same H-vector (all lower anchors simply repeat).

## A scalar shift trace is an exact chord read

For m≥3 choose known coefficients w_i with the top two nonzero and observe the trace
```
g_(a,b)(s) = Σ_(i=2)^m w_i[H_i(s+a)+H_i(s+b)],   s mod P.
```
This is one scalar per simultaneous shift of the window; it is not a claim about two raw observations of arbitrary endpoint windows. In characteristic zero, lower-period layers do not contribute to frequency 1 of the P-cycle. Writing ζ=e^(2πi/P) and Fourier coefficients with the negative exponential, the frequency-1 output divided by its known base coefficient w_m Ĥ_m(1) is ζ^a+ζ^b. The coefficient being divided by is nonzero: by anti-periodicity its value is twice that of the first-half polynomial at a primitive P-th root, and the first-half polynomial is not zero and has degree below deg Φ_P=P/2. This same reasoning works for every primitive character of the top layer.

A nonzero sum of two unit-circle points has a unique unordered pair of summands: their common midpoint fixes the perpendicular chord, including its degenerate coincident case. If the sum is zero, the endpoints are antipodal. Then frequency 2, divided by its known coefficient from layer m−1, reads 2ζ^(2a). The top layer contributes zero at that frequency, and lower layers also vanish. This gives a modulo P/2, exactly the remaining information in the antipodal unordered pair. Thus one complex Fourier read suffices except when it vanishes, when a second read suffices. Both are processed aggregates, not claimed to be cheap raw samples.

## Exact temporal period modulo an odd integer

Assume the w_i are integers and the top two are units modulo M. Each H_i has exact period 2^i there, since its anti-period shift changes a nonzero vector's sign and its consecutive difference is a unit. The sum H_i(s+a)+H_i(s+b) vanishes identically exactly if b−a=2^(i−1) modulo 2^i: if a shift negates H_i, twice that shift must be a period, and the shift is not a period itself. Otherwise the corresponding sum still has exact period 2^i by anti-periodicity. Lower layers cannot cancel that last half-period change. Hence g_(a,b) has exact period P unless b−a=P/2, in which case the next layer is doubled and gives exact period P/2. For even m, the signed Pfaffian slope at complete blocks is one physical scalar with all the layer weights equal to ±1, by the [transitive cofactor formula](https://github.com/eliottcassidy2000/math/commit/0845b9aa63d4a8ff91eae0888c92b0113461017b).

This uses the known [Rule 30 rim periodic geometry](https://www.wolframscience.com/nks/notes-2-1--rule-30/), not a phase-equidistribution claim. The odd-modulus period statement does not assert that complex chord inversion carries over after reducing modulo a prime.

## Replay

The exact integer replay regenerates the physical rim, checks 10,220 modular two-snapshot phase keys, 1,260 shifted scalar periods, and 700,060 unordered chord keys in the cyclotomic half-basis. It also checks the one-snapshot collision at every tested available anchor depth.

```js
const N=1024,W=26,row=new Uint8Array(W);row[0]=1;
const cols=Array.from({length:W},()=>new Uint8Array(N));
for(let t=0;t<N;t++){
 for(let j=0;j<W;j++)cols[j][t]=row[j];
 for(let j=W-1;j>0;j--)row[j]^=row[j-1]|(row[j-2]??0);
}
const H=[null,null];let old=1;
for(let j=1;j<W;j++){
 let p=1;while(cols[j].some((a,t)=>a!==cols[j][(t+p)%N]))p*=2;
 if(p<=old)continue;if(p!==2*old)throw Error("not doubling");old=p;
 if(p===2)continue;
 const z=Array.from(cols[j].slice(0,p),(b,t)=>(2*b-1)*(t%2?-1:1));
 const a=[z.slice(0,p/2).reduce((x,y)=>x+y)];
 for(let t=1;t<p;t++)a[t]=a[t-1]-2*z[t-1];
 if(a.some((v,i)=>v!==-a[(i+p/2)%p]))throw Error("anti");
 H.push(a);
}
const mod=(x,p)=>((x%p)+p)%p;
let lifts=0,periods=0,chords=0;
for(let m=2;m<=10;m++){
 const P=1<<m,U=P/2;
 if(!H[m].some(x=>x===0))throw Error("single snapshot lower");
 for(const M of [3,5,9,15,101]){
  const seen=new Set();
  for(let t=0;t<P;t++){
   const v=H.slice(2,m+1).flatMap(a=>[mod(a[t%a.length],M),mod(a[(t+1)%a.length],M)]).join(",");
   if(seen.has(v))throw Error("snapshot collision");seen.add(v);lifts++;
  }
  if(m>=3&&m<=8)for(let r=0;r<P;r+=2){
   const S=Array.from({length:P},(_,t)=>H.slice(2,m+1).reduce((q,a)=>q+a[t%a.length]+a[(t+r)%a.length],0));
   let u=1;while(S.some((v,t)=>mod(v-S[(t+u)%P],M)))u*=2;
   if(u!==(r===U?U:P))throw Error("period");periods++;
  }
 }
 if(m>=3){
  const seen=new Set();
  for(let a=0;a<P;a++)for(let b=a;b<P;b++){
   const x=a%U,y=b%U,s=(a<U?1:-1),t=(b<U?1:-1);
   const v=x!==y?[x,s,y,t].toString():(s+t? [x,s+t].toString():"anti"+x);
   const key=x!==y&&x>y?[y,t,x,s].toString():v;
   if(seen.has(key))throw Error("chord collision");seen.add(key);chords++;
  }
 }
}
console.log({lifts,periods,chords});
```
