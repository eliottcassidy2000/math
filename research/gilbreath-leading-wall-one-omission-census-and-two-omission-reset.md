# Leading-wall omission census: 11,987 and the unique in-cap two-omission failure to 997

This is a finite audit of actual prime subsequences, not a counterexample on consecutive primes. It extends the [prime-3 normalized omission frontier](https://github.com/eliottcassidy2000/math/blob/ddb9b8223e0844638053fad8ccd1dd0b6f04b1fc/research/gilbreath-prime-omission-frontier-for-terminal-shelf-merging.md), which requires a merged shelf history, and the [anchored reset induction counterexample](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-terminal-reset-not-closed-under-two-consecutive-prime-appends.md), which allowed more prior omissions.

Keep 2 and 3 fixed. Across all 1,435 single omissions allowing a subsequent endpoint at or below 11,987, the only first bad leading walls are 3 at these `(omitted prime, first bad terminal)` pairs:

    (5,7), (7,11), (11,13), (23,29).

All four fail at the very first append after the omission. The other 1,431 omissions survive through the last endpoint. In the normalized half-gap array the same four apices are 2, and each final shelf is still exactly {0,2}. The raw one-omission census does not require shelves to have merged and hence also particularizes the older bounded merged-shelf exclusion.

The match between the two models is exact up to first failure: the tail from 3 onward has first differences equal to twice the half-gap tape. After any wall height 1, the next ordinary height is |1−2u|, where u is the next normalized apex. The two success tests are therefore u∈{0,1} and wall=1; a first nonbinary u≥2 causes height 2u−1 at the same terminal prime. This is an exact transfer of failure certificates, not an induction guaranteeing the normalized bound.

With exactly two skipped primes, a history with a first bad wall before the second omission is already ruled out. Of 12,887 admissible choices of the two omitted primes through endpoint 997, nine first failures occur. Eight are immediate and exceed the old reset cap. The ninth is the **unique in-cap failure** in this range, omitting 59 and 67: height 1 at 53,61,71, then **3 at 73**. The right edge at 61 is complete. At 71 the first nontrivial driver 10 exceeds its suffix budget 6, although the cap still allows the next gap all the way through 16. The genuine next gap 2 lies in the new hole. The 73 witness is not a new half-gap witness; what the audit adds is its uniqueness for an in-cap leading-wall failure through 997, plus the complete-to-incomplete transition with exactly two omissions. Thus the previous next-prime cap cannot rescue this induction even with only two errors far back in the prime history.

## Replay for the leading wall

```js
const L=12000, sieve=new Uint8Array(L), P=[];
for(let p=2;p<L;p++)if(!sieve[p]){
  P.push(p);
  for(let j=p*p;j<L;j+=p)sieve[j]=1;
}
const R=new Uint16Array(P.length), A=new Uint16Array(P.length),
      B=new Uint16Array(P.length);
function add(e,l,p){
  let x=p;
  for(let k=0;k<l;k++){const y=e[k];e[k]=x;x=Math.abs(x-y);}
  e[l]=x;return x;
}
function reset(e,l){
  let cap=2,whole=true;
  for(let k=l-2;k>0;k--){if(e[k]>cap)whole=false;cap+=e[k];}
  return [whole,cap];
}
let one=[],two=[],admitted=0;
const M=P.findIndex(p=>p>997);
for(let a=0;a<P.length;a++){
  if(a>=2&&a+1<P.length){
    A.set(R);
    for(let b=a+1;b<P.length;b++){
      if(b+1<M){
        B.set(A);admitted++;
        for(let j=b+1;j<M;j++){
          const [whole,cap]=reset(B,j-2),gap=P[j]-B[0],h=add(B,j-2,P[j]);
          if(h!==1){two.push([P[a],P[b],P[j],h,j-b-1,whole,gap<=cap]);break;}
        }
      }
      const h=add(A,b-1,P[b]);
      if(h!==1){one.push([P[a],P[b],h,b-a-1]);break;}
    }
  }
  add(R,a,P[a]);
}
if(admitted!==12887||one.length!==4||two.length!==9||
   String(two.filter(v=>v[6])[0])!=="59,67,73,3,1,false,true"||
   two.filter(v=>v[6]).length!==1)throw Error(JSON.stringify({admitted,one,two}));
console.log({one,two,admitted,through:P.at(-1)});
```

Open issue: find an arithmetic invariant of the genuine full prefix that maintains the complete reset or a weaker sufficient condition. The two-omission witness isolates what that invariant must rule out; the long single-omission survival is not a proof that only immediate failures can happen.
