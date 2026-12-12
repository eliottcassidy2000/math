# Adjacent Hamilton-count Collatz orbits reunite on a positive-density set

For the strong Hamilton counts N_-(w)=77*2^w-33 and N_+(w)=77*2^w-31, the [finite negative-cycle shadow](https://github.com/eliottcassidy2000/math/commit/ee9eff1cf890592ec179dae81b07f4bbe526c65f) ends after exactly w shortcut steps. [Post-exit survival](https://github.com/eliottcassidy2000/math/commit/b0fed487d743a872885a94c153cfab872862325d) keeps each height above its own start. A different question is whether the two trajectories meet at the **same** time after that exit.

**Exact finite-horizon density.** The natural density of widths at which the two trajectories are equal at some common time w+t with 0<=t<=16 is
```
22485 / 180224 = 0.124761408... .
```
The count comes from an exhaustive, exact modular replay, not sampling positive widths. On every counted progression the reunion is an affine identity in 2187^j. For large widths it takes place while the merged value is still above both starts. No assertion is made about what the merged trajectory does afterward.

## A simple infinite progression

Take w=11+11j with j=2 mod 16, equivalently w=33 mod 176. The lower and upper parity words for the first six shortcut steps after the shadow are respectively 100001 and 010000 (1 means odd). Both yield the same value
```
(1515591 * 2187^j - 271) / 64
```
at time w+6. Thus the two adjacent strong Hamilton counts, despite different finite descent histories, have identical positive Collatz tails from this time on. This means their eventual convergence answers agree on this progression, not that either answer is proved.

## Certification of the density

Write w=w_0+11j with 11<=w_0<=21 and j>=0, ignoring finitely many smaller widths. At exit each seed has the form aD^j+b with D=2187 and explicit constants a,b depending only on w_0 and the seed. At time t after exit an allowed parity prefix writes the state as (A D^j+B)/2^t. Start with A=a,B=b; an odd step updates (A,B) to (3A,3B+2^t), while an even step leaves the numerator coefficients unchanged. The coefficients in both trajectories can be calculated symbolically while all parity branches are obtained using only D^j modulo 2^16.

Since D=3^7, its order modulo 2^16 is 2^14. In each of the 11 width phases, test all 16384 residues of j. For each pair of resulting prefixes, (A,B) equality certifies reunion for every width in the class. If these coefficients are not equal, the exact reunion equation is nonzero and linear in D^j, hence has at most one solution for that residue and that time. There are only finitely many residue-time pairs, so these exceptions do not affect the density. Each class has the same width density 1/(11*16384).

The phase counts w_0=11 through 21 in order are
```
3824, 973, 1778, 3670, 3635, 1137, 2637, 1764, 1750, 598, 719.
```
For any of these progressions, after at most 16 steps the exit height can have shrunk by at most 2^16. Since D>2048, it is still above both starts of order 2048^j for sufficiently large j. That last conclusion uses no assumptions about later parities.

## Replay

The branching calculation takes only a residue of D^j, while its affine coefficients remain exact integers. It enumerates 180,224 width classes, gives the phase counts and time histograms, and checks the illustrative six-step identity through the coefficient calculation.

```js

const D=2187n;
function seed(c,w){let a=77n;for(let i=0;i<w;i++){if(c&1n){c=(3n*c+1n)/2n;a*=3n;}else c/=2n;}return [a,c];}
function run(w,P,lim){
 const [a,b]=seed(-33n,w),[c,d]=seed(-31n,w);
 let A=a,B=b,C=c,F=d,x=a*P+b,y=c*P+d,Q=1n,xx='',yy='';
 for(let t=0;t<=lim;t++){
  if(A===C&&B===F)return [t,A,B,Q,xx,yy];
  xx+=(x&1n);yy+=(y&1n);
  if(x&1n){A*=3n;B=3n*B+Q;x=(3n*x+1n)/2n;}else x/=2n;
  if(y&1n){C*=3n;F=3n*F+Q;y=(3n*y+1n)/2n;}else y/=2n;
  Q*=2n;
 }
 return null;
}
const H=16,M=1n<<BigInt(H),L=1<< (H-2),out=[];
for(let w=11;w<=21;w++){
 let matches=0,best=null,P=1n;const hist=Array(H+1).fill(0);
 for(let j=0;j<L;j++){
  const z=run(w,P,H);
  if(z){
   const [t,A,B,Q,x,y]=z;hist[t]++;matches++;
   if(!best||t<best[1])best=[j,t,String(A),String(B),String(Q),x,y];
  }
  P=P*D%M;
 }
 out.push([w,matches,best,hist]);
}
console.log(out);

```
