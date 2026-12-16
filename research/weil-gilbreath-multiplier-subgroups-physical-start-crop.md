# A full multiplier subgroup pins the physical start of the two-ended wheel

The [two-sign result](https://github.com/eliottcassidy2000/math/blob/71f10e0ad402eba65f44b254683e0a4479b7898c/research/fermat-gilbreath-physical-start-both-signs-exact-crop.md) asks that both complete phase charts use the same physical start for shifts a and −a. Here require that same start for **every** shift ga with g in a multiplicative subgroup J of order h>2. Keep the same crop units of eight flat marks. Up to three crop units total, and for p>6256, the only candidate physical start is **−35 mod p**, independently of the nonzero shift.

For groups of orders 3, 4 and 6, the exact census below holds for every prime p>618253 supporting the indicated group. The table counts *cosets of J*, or h times as many individual shifts. In every row six cosets are obstructed for every crop of at most three units, even though the rest have a common start after a small crop. All unlisted cosets take one unit. The obstruction cosets are those of 35, 33/2, 26/3, 9/2, 18/5, 33.

| h | p mod 8 | exactly 2 units | exactly 3 units |
|---:|:---|---:|---:|
| 3 | 1 or 5 | 7 | 1 |
| 3 | 3 | 9 | 0 |
| 3 | 7 | 6 | 2 |
| 4 or 6 | 1 or 5 | 4 | 3 |
| 6 | 3 | 8 | 0 |
| 6 | 7 | 6 | 2 |

For example at h=3 and p≡7 mod 8 the two three-unit classes have representatives 6 and 30. At h=4 or 6 and p≡1 mod 8 they have representatives 4, 15 and 20. Order 4 cannot occur when p is 3 or 7 mod 8. A group-coset result is not a claim of consecutive prime packets.

## The pin comes from a second moment

For shift a and starting residue x, put t=−(x+35)/a. For shift ga, the normalized label is g^(−1)t. The flat holes of a phase with deficit d are the consecutive labels [6−d,5]. After no more than three crop units, d≤32, so the whole orbit must lie inside [−26,5]. If t≠0, its h labels are all distinct; the sum of their squares is a positive integer at most 6256. Modulo p, however, that sum is t² times the sum of the inverse squares in J, which vanishes for h>2. This is impossible for p>6256. Thus t=0. In contrast order two has a nonzero second moment, so the sign test can allow a start away from −35.

At t=0 a flat phase passes exactly when d≥6. A nonflat mark (j,b) then forbids the shift coset of (35−b)/j if j≠0. The j=0 marks have b≠35 and forbid nothing for these primes. The two crop choices are independent at this fixed start. In the rational chart for odd h compare signed ratios; for even h compare up to sign. Distinct rational values can have equal hth powers modulo p only when p divides the difference of the hth powers after cross multiplication. The small integer factors in the replay bound all these exceptional primes (the sufficient cutoff is not asserted sharp). The six permanent obstructing cosets come from the two heads, which do not move when the right strips are cropped. The replay evaluates the surviving rational classes at every crop from zero to three.

Three archive distinctions feed into this test: [the common-start tax](https://github.com/eliottcassidy2000/math/blob/bd048177571a47b3af95b15834fda50c4e2248c9/research/gilbreath-two-ended-phases-common-start-tax.md) retains the actual coordinate; [arbitrary normalized-hole dilation](https://github.com/eliottcassidy2000/math/blob/7b9e447d820c4634632ded241a278fc1caa55d4d/research/gilbreath-two-phase-arbitrary-dilation-shutdown-sharp-stabilization.md) keeps only a two-way relation, not an orbit; [the two-ended boundary resonance](https://github.com/eliottcassidy2000/abstract-structures/blob/0e0436bf8d310c25e2abb400cd0923e41730b964/abstract-concepts/gilbreath-two-ended-boundary-survivor-resonance.md) measures residual collision multiplicities rather than counting cosets.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]],D={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function keys(r,h){
 const ev=h%2===0, C=[];
 for(let i=0;i<2;i++){
  const def=D[r][i],Q=[];
  for(let k=def>=6?0:1;k<=3;k++){
   const F=H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[j+6-def-8*k,b]));
   Q[k]=new Set(F.filter(([j])=>j!==0).map(([j,b])=>{
    const g=gcd(35-b,j)*Math.sign(j),n=(35-b)/g;return [ev?Math.abs(n):n,j/g].join('/');
   }));
  } C.push(Q);
 }
 return C;
}
function table(r,h){
 const C=keys(r,h),U=[...new Set(C.flatMap(Q=>Q.flatMap(F=>[...F])))];
 const freq=[0,0,0,0];const hard=[];
 for(let a of U){
  const k=C.map(Q=>Q.findIndex(F=>F&&!F.has(a)));
  if(k.some(i=>i<0)){freq[0]++;continue;}
  if(k[0]+k[1]>3)throw Error('crop');
  freq[k[0]+k[1]]++;if(k[0]+k[1]===3)hard.push(a);
 }
 let cutoff=6256;
 const primeMax=v=>{v=Math.abs(v);let m=1;for(let p=2;p*p<=v;p++)if(v%p===0){m=p;while(v%p===0)v/=p;}return Math.max(m,v);};
 const Z=U.map(a=>a.split('/').map(Number));
 for(let i=0;i<Z.length;i++)for(let j=0;j<i;j++){
  let [n,d]=Z[i],[m,e]=Z[j],a=n*e,b=m*d;
  const F=h===3?[a-b,a*a+a*b+b*b]:h===4?[a-b,a+b,a*a+b*b]:[a-b,a+b,a*a+a*b+b*b,a*a-a*b+b*b];
  if(F.some(v=>!v))throw Error('rational collapse');
  cutoff=Math.max(cutoff,...F.map(primeMax));
 }
 return {freq,hard,cutoff};
}
const want={
 '1,3':[6,22,7,1], '3,3':[6,23,9,0], '5,3':[6,22,7,1], '7,3':[6,21,6,2],
 '1,4':[6,21,4,3], '5,4':[6,21,4,3],
 '1,6':[6,21,4,3], '3,6':[6,23,8,0], '5,6':[6,21,4,3], '7,6':[6,21,6,2]
};
let K=0;
for(const [rh,v] of Object.entries(want)){
 const [r,h]=rh.split(',').map(Number),T=table(r,h);
 if(String(T.freq)!==String(v))throw Error([r,h,T]);K=Math.max(K,T.cutoff);
}
if(K!==618253)throw Error(K);

```
