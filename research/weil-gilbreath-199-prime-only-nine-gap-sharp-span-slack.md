# Sharp prime-only span slack at the nine-gap prefix ending at 199

The true ninth next prime is 257, so the original half-span is 29. The [one-value guard 207](https://github.com/eliottcassidy2000/math/blob/76efbb98351ca5f46869fb9e3ea255f83e38f0ea/research/nemenyi-gilbreath-prime-199-unique-207-guard.md) and the [37 bad tapes](https://github.com/eliottcassidy2000/math/blob/6f82991a3fcd8f6fb532e80512cf660912379e7a/research/riemann-gilbreath-prime-199-nine-gap-unsafe-cones.md) address the base span. This note lets the span grow but requires all nine new endpoints to be prime. Endpoints may skip primes. All tests below use literal right-edge folds from the genuine prefix through 199.

- The first bad span for **any** of the nine exits is **47**, or 18 spare half-gap units. Its unique failing tape is `251,257,263,269,271,277,281,283,293`: the first append, at 251, has height 4. At span 47 there are 11,440 prime-only tapes total.
- If only the **ninth** exit matters, the first bad span is **56**, with exactly five bad tapes, all ending at 311 with height 2. There are 48,620 prime-only tapes up to this bound. One witness is `251,257,263,271,277,281,293,307,311`.
- In the looser composite models the unique one-value guard loses its effect much sooner. Already at span **30**, gaps `2,1,21,1,1,1,1,1,1` avoid 207 but fail at their third exit, at 247, with height 2. Thus no single-value guard works at span 30 (at 29, 207 was the only one that could work). The other guard types have separate upper-bound failures below.

For clarity, the latter two tests fail **by 31** and the whole-wheel 3 fails **by 33**, not necessarily at those first spans. The three following exact certificates list the indicated upper bounds: whole-wheel 23, `2,1,21,1,1,2,1,1,1` (31); rank-1 modulus 21, `3,1,1,1,21,1,1,1,1` (31); whole-wheel 3, `2,1,21,2,1,2,1,2,1` (33).

This is the endpoint-grid and first-hit distinction seen in the [startup prime-only margin](https://github.com/eliottcassidy2000/math/blob/52f0a358f5b1d3dcff13fbeaade40e6ae82ae8fe/research/lagrange-gilbreath-eight-append-sharp-wheel-span-slack.md): the set of allowed marked endpoints factors over primality, but actual adjacency does not. Pinning the endpoint at each tested span does not rescue either first counterexample. No failure on a consecutive-prime tape is claimed.

```js
const p=199,P=[];
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
for(let x=3;x<=311;x++)if(prime(x))P.push(x);
const j=P.indexOf(p);
function add(E,x){const v=[x];for(const d of E){x=Math.abs(x-d);v.push(x);}return v;}
let E=[];for(let i=1;i<=j;i++)E=add(E,(P[i]-P[i-1])/2);
let first=-1,last=-1,firstT=[],lastT=[],n=0,nFirst=0;
for(let end=j+9;end<P.length;end++){
 let badA=[],badZ=[];
 function go(start,prev,e,seq,failed){
  if(seq.length===8){
   const y=add(e,(P[end]-prev)/2).at(-1);n++;
   if(failed||y>1)badA.push(seq.concat(P[end]));
   if(y>1)badZ.push(seq.concat(P[end]));return;
  }
  for(let h=start;h<end-7+seq.length;h++){
   const v=add(e,(P[h]-prev)/2);
   go(h+1,P[h],v,seq.concat(P[h]),failed||v.at(-1)>1);
  }
 }
 go(j+1,p,E,[],false);
 if(first<0&&badA.length){first=P[end];firstT=badA;nFirst=n;}
 if(last<0&&badZ.length){last=P[end];lastT=badZ;break;}
}
if(first!==293||last!==311||firstT.length!==1||lastT.length!==5||nFirst!==11440||n!==48620)throw Error("prime-only frontier");
const X=[[2,1,21,1,1,1,1,1,1],[2,1,21,1,1,2,1,1,1],[3,1,1,1,21,1,1,1,1],[2,1,21,2,1,2,1,2,1]];
const tests=[T=>!T.includes(207),T=>T.every(x=>x%23),T=>T[0]%3&&T[0]%7,T=>T.every(x=>x%3)];
for(let j=0;j<X.length;j++){
 let E0=E,q=p,max=0,T=[];for(const x of X[j]){q+=2*x;T.push(q);E0=add(E0,x);max=Math.max(max,E0.at(-1));}
 if(!tests[j](T)||max<=1)throw Error("guard witness");
}
console.log({first,firstT,last,lastT,nFirst,n});
```
