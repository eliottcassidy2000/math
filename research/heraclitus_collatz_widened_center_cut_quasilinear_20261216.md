# The widened center lower certificate has a common linear slope with periodic corrections

The [exact budgets at widening 4, 16 and 64](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) work by charging a cut price and counting stock at normalized affine centers. On that same 30-wrap model at distance 192D and length 888D, its **center-count lower certificate**, excluding the mandatory 72D centers, has slope

    650831/2002 = 325 + 181/2002.

More precisely at D=4^k, k≥2, the certificate is ceil(650831 D / 2002) plus a correction in [−5,0], with period 30 in k on both rails. Therefore no widening D≥64 along this progression can come in at the simple scaled budget 325D. At D=256 the lower counts are 83,224 plus and 83,222 minus; at D=1024 both are 332,893. These last numbers are **lower bounds**, not additional optimal inventories. The [paired-endpoint reflection](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md) bounds the difference of actual optima; it is separate from this common leading lower bound.

## Rational-center sweep

If the product phase is n/242, its center is the fraction P/n in lowest terms. At each phase the half-open product intervals have endpoints j(D(m_i−s)+s) and j(D(m_i+12−s)+s). Divide by n. Sweep their rational affine endpoints together. On each interval, the live mask is fixed at each phase. A center of exact reduced denominator b participates exactly at live phases with b dividing n. This is the same center equivalence as the published numerical census, now counted without visiting any individual product.

For each segment and each reduced denominator b, add the prices of all its live phases divisible by b. Charge the sum to S if mask 584 is live at such a phase, and otherwise add its positive excess over four to the bonus B. The number of such centers in [l,r) is the number of coprime numerators in [bl,br). For each reduced residue modulo b it is a difference of two ceilings. The floor corrections depend only on endpoints modulo one; the leading density of these centers per unit length is φ(b). The replay verifies all endpoint pairs keep their order for every integer D≥1, by comparing affine coefficients and their values at D=1. Distinct product phases are separated and remain inside the queried cap by the same check; the (excluded) 31st wrap of the least order starts at the cap.

The endpoint coefficient denominators divide P=2,378,376. Hence moving D to D+P changes each count by exactly its interval-length slope times φ(b)P, so S and B are affine on every D mod P. The exact rational sweep gives S/D→2338/11 and B/D→359452/1001 independently on the two rails. The published cut gives ceil((1872D−S−B)/4), yielding the displayed slope. P is divisible by 4004, so subtracting the ceiling of the rational line preserves periodicity mod P. From D=16 the powers of four have 990 residues modulo P; checking that complete orbit gives the smaller 30-step correction. In particular the possible discrepancy from the rational line is bounded, while the discrepancy from 325D grows at least linearly. No Collatz descent conclusion follows.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;


const gl=(a,b)=>b?gl(b,a%b):a;
const divs=n=>Array.from({length:n},(_,j)=>j+1).filter(d=>n%d===0);
const L=[...new Set(Z.flatMap(([a,b],i)=>Array.from({length:30},(_,k)=>(k+1)*a*242/b).filter(n=>n<31*242)))].sort((a,b)=>a-b);
const Q=L.reduce((t,n)=>t*BigInt(n)/gl(t,BigInt(n)),1n)*5n;
const ds=new Map(L.map(n=>[n,divs(n)]));
const phis=new Map([...new Set([...ds.values()].flat())].map(b=>[b,Array.from({length:b},(_,i)=>i+1).filter(u=>gcd(u,b)===1)]));
const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
function fast(D,neg,asym=false){
 const s=neg?-1:1,m0=neg?1536*242*2000-373421865-12:373421865;
 const ev=new Map(), add=(u,n,i)=>{if(!ev.has(u))ev.set(u,[]);ev.get(u).push([n,i]);};
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
  let [a,b,d]=Z[i];if(neg)d=12*(a-b)-d;
  const n=j*a*242/b;if(n>=31*242) continue;
  const m=(a*m0+d)/b;if(!Number.isInteger(m))throw Error('m');
  const start=BigInt(j)*(BigInt(D)*BigInt(m-s)+BigInt(asym?0:s))*(Q/BigInt(n));
  add(start,n,i);add(start+BigInt(12*j*D)*(Q/BigInt(n)),n,i);
 }
 const xs=[...ev.keys()].sort((a,b)=>a<b?-1:1), map=new Map();
 let S=0n,B=0n;
 for(let i=0;i<xs.length-1;i++){
  for(const [n,j] of ev.get(xs[i]))map.set(n,(map.get(n)??0)^(1<<j));
  const live=new Map();
  for(const [n,m] of map)if(m&&(cost(m)||m===584))for(const b of ds.get(n)){
   const v=live.get(b)??[0,0];if(m===584)v[1]=1;v[0]+=cost(m);live.set(b,v);
  }
  for(const [b,[p,h]] of live)if(p&&(h||p>4)){
   let w;
   if(asym)w=BigInt(phis.get(b).length)*(xs[i+1]-xs[i]);
   else {
    const start=ceil(xs[i]*BigInt(b),Q),finish=ceil(xs[i+1]*BigInt(b),Q),d=BigInt(b);
    w=phis.get(b).reduce((acc,r)=>acc+ceil(finish-BigInt(r),d)-ceil(start-BigInt(r),d),0n);
   }
   if(h)S+=w*BigInt(p);else B+=w*BigInt(p-4);
  }
 }
 if(asym){const rat=x=>{const g=gl(x,Q);return [String(x/g),String(Q/g)];};return [rat(S),rat(B),rat(1872n*Q-S-B)];}
 return [String(S),String(B),String(ceil(1872n*BigInt(D)-S-B,4n))];
}

const check=(x,s)=>{if(!x)throw Error(s);};
for(const neg of [0,1]){
 const m0=neg?1536*242*2000-373421865-12:373421865,s=neg?-1:1;
 const X=[], intervals=new Map();let per=1n;
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
   let [a,b,d]=Z[i];if(neg)d=12*(a-b)-d;
   const n=j*a*242/b;
   check(n!==31*242,'no cap equality among j<=30');
   if(n>31*242)continue;
   const m=(a*m0+d)/b,ends=[];
   for(const k of [0,12]){
     const a=BigInt(j)*BigInt(m-s+k)*(Q/BigInt(n)),b=BigInt(j*s)*(Q/BigInt(n));
     const v=Q/gl(a,Q);per=per*v/gl(per,v);X.push([a,b]);ends.push([a*BigInt(n),b*BigInt(n)]);
   }
   if(!intervals.has(n))intervals.set(n,[]);
   intervals.get(n).push(ends);
 }
 for(const [a,b] of X)for(const [c,d] of X)
   if(a>c)check(a+b>c+d,'fixed endpoint order');
 for(let i=0;i<L.length;i++)for(const [lo,hi] of intervals.get(L[i])){
   const capA=31n*BigInt(m0-s)*Q, capB=31n*BigInt(s)*Q;
   check(hi[0]<capA && hi[0]+hi[1]<capA+capB,'cap gap');
   if(i+1<L.length)for(const [up] of intervals.get(L[i+1]))
     check(hi[0]<up[0] && hi[0]+hi[1]<up[0]+up[1],'phase gap');
 }
 check(per===2378376n,'rational endpoint period');
 check(JSON.stringify(fast(1,neg,true))===JSON.stringify([['2338','11'],['359452','1001'],['1301662','1001']]),'exact slopes');
}
check(fast(256,0)[2]==='83224'&&fast(256,1)[2]==='83222','256');
check(fast(1024,0)[2]==='332893'&&fast(1024,1)[2]==='332893','1024');
const per=2378376n,L0=16n, list=[];let d=L0;
do {
 list.push([0,1].map(neg=>Number(BigInt(fast(Number(d),neg)[2])-ceil(1301662n*d,4004n))));
 d=4n*d%per;
}while(d!==L0 && list.length<991);
check(list.length===990&&d===L0,'power orbit');
check(list.every((t,i)=>t.every((r,s)=>r>=-5&&r<=0&&r===list[i%30][s])),'exact correction range and period');
console.log('exact rational slope and 990 power residues checked');

```

## Parallel results

The [independent minimal ceiling formula](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) gets the same residues with a twenty-endpoint sweep; [further cancellation](https://github.com/eliottcassidy2000/math/blob/43b9c94a7bc2a618fe456def7a0302dfac0249f3/research/weil-collatz-widened-center-cut-period-12012.md) gives width period 12,012. [Later integer certificates](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) attain the cut at widths 256 and 1024, among others. The sweep above is independent lower-certificate verification rather than the upper construction.
