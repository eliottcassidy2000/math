# The primitive high-plateau wheel spectrum through period 28

The [four-prime folded graph](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md) first cycles at cap 153 via period 28. The [period-four and period-eight formulas](https://github.com/eliottcassidy2000/math/blob/1b8c38a891686eb7bf086cb4cbdff22e6342275b/research/gilbreath-positive-plateau-wheel-four-and-eight-period-thresholds.md) put those two shorter periods much farther out when 11 is added. Here are exact first caps for each intermediate *least* period with positive lower first-row height and high second row (c≥H/2):

| Least period | wheel 3×5×7 | wheel 3×5×7×11 | four-prime witness (x,a,b) |
|---:|---:|---:|:---|
| 4 | 72 | 772 | (383, 1, 388) |
| 8 | 78 | 777 | (378, 3, 393) |
| 12 | 120 | 300 | (90, 15, 180) |
| 16 | 84 | 420 | (150, 15, 225) |
| 20 | 162 | 204 | (21, 15, 138) |
| 24 | 84 | 312 | (63, 15, 174) |
| 28 | 144 | 153 | (12, 15, 96) |

So period 20 first appears at **204**, while period 12 needs **300** and period 16 needs **420**. There is no monotone ordering in period. These are local wheel thresholds, not actual infinite prime patterns. The table bounds the tested least periods only, not all periods beyond 28.

## A finite exact reduction by primitive necklaces

Write the first-difference magnitudes as a and b, with b−a≥H/2. Any two successive large steps have opposite signs, since otherwise their net displacement is at least 2b−a≥H. Group each large step's two endpoint half-gaps into a pair. The lower coordinates then change by ±a at each pair-to-pair transition, and the order within the pair alternates.

For a repeated word the origin is arbitrary, but shifting by a true period preserves the small/large distinction and the direction on a large step. The period is therefore four times an integer k. The lower coordinates along its 2k pairs are x+a d_i, with normalized minimum d_i=0. They are traced by a balanced cyclic binary step word of length 2k. The least period is 4k exactly when that step word is primitive: a smaller rotational period of a balanced step word is itself balanced and even, so repeating it also restores the pair-order phase. Conversely decreasing the half-gap period would give a shorter period in the step word. Test only the lexicographically first rotation of each primitive word, but retain **both** initial pair orders because a change of origin by one pair reverses that order. This enumerates 1,1,3,8,25,75,245 marked lower shapes before the two initial orders.

Let w=max d_i and S=Σ d_i. The total advance in half-gap units is 2[k(2x+b)+aS]. Each wheel prime must divide the bracket, or indefinitely many periods visit every residue. If g=gcd(k,W), this is possible only when g divides aS. In that case b is in the unique progression

    b ≡ −2x − (k/g)^(-1)·(aS/g)  (mod W/g).

The height cap in a word is exactly x+wa+b, and the high condition is b≥x+(w+2)a. Those two inequalities make the search finite. The modular progression is a necessary first test only: after choosing a candidate b, test the whole set of prefix offsets at each prime. A missed class at each prime is equivalent to one common safe starting class by CRT. Searching up to cap 800 suffices because the replay finds each first witness below that cap. Shrinking the search cap after a witness preserves every possible improvement.

The calculation explains part of the variation: the factor dividing k reduces the modulus constraining the period advance, but it does not choose which residues the intermediate offsets may occupy. The [clock versus cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) gives a useful comparison: a return congruence is not a proof that all the marked internal addresses survive.

```js
const mod=(n,m)=>(n%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function walks(k){
 let D=[], n=2*k;
 for(let i=0;i<2**n;i++){
  let w=i.toString(2).padStart(n,'0');if(w.split('1').length-1!==k)continue;
  let rot=Array.from({length:n},(_,i)=>w.slice(i)+w.slice(0,i));
  if(rot.slice(1).includes(w)||rot.some(v=>v<w))continue;
  let z=0,d=Array.from(w,u=>{const q=z;z+=u==='1'?1:-1;return q;});
  let lo=Math.min(...d);d=d.map(v=>v-lo);D.push({d,w:Math.max(...d),S:d.reduce((s,v)=>s+v,0)});
 }
 return D;
}
function first(P,k,cap){
 let W=P.reduce((m,p)=>m*p,1),g=gcd(W,k),M=W/g,ik=Array.from({length:M},(_,i)=>i).find(i=>(k/g*i)%M===1%M),res=null,np=0;
 for(const {d,w,S} of walks(k))for(let a=1;2+(2*w+2)*a<=cap;a++){
  if(a*S%g)continue;
  const base=mod(-ik*(a*S/g),M);
  for(let x=1;2*x+(2*w+2)*a<=cap;x++){
   const lo=x+(w+2)*a;let b=lo+mod(base-2*x-lo,M);
   for(;x+w*a+b<=cap;b+=M){
    np++;
    for(let s=0;s<2;s++){
     const arr=d.flatMap((v,j)=>{const y=x+v*a;return (j+s)%2?[y+b,y]:[y,y+b];});
     if(!P.every(p=>{let q=0;const T=new Set([0]);for(const u of arr){q=(q+u)%p;T.add(q);if(T.size===p)return false;}return q===0;}))continue;
     const H=x+w*a+b;if(!res||H<res.H){cap=H;res={H,x,a,b,s,arr};}
    }
   }
  }
 }
 return {res,np,walks:walks(k).length};
}
const expected=[[72,78,120,84,162,84,144],[772,777,300,420,204,312,153]];
for(const [i,P] of [[3,5,7],[3,5,7,11]].entries()){
 for(let k=1;k<=7;k++)if(first(P,k,800).res?.H!==expected[i][k-1])throw Error(P+' '+k);
}

```
