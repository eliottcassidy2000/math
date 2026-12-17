# A sharp single-odd-branch test inside the no-111 ascent corridor

Use shortcut Collatz and the [universally nondescending no-111 classes](https://github.com/eliottcassidy2000/math/blob/4a19181a4058de04edf17577e92d1ec3fcb3340f/research/fermat-collatz-no-111-nondescending-lift-sharp-growth.md). A parity block 100 starting at z forces z≡5 mod 8. It gives a genuine fresh meeting:
```text
T³(z) = (3z+1)/8 = T((z−1)/4).
```
The rival preimage is odd and the actual incoming predecessor at the meeting is even. If z≤4 times the initial seed x, then (z−1)/4<x. This certifies that the initial seed joins a smaller orbit at a marked time before any first drop in a universally nondescending window. It does not certify that all seeds get such a join.

For a marked prefix of length i ending just after 100, write its exact forward iterate as y=(3^k x+C)/2^i. The rival is (2y−1)/3. For the whole starting residue class, the strict smaller-source inequality is
```text
(2·3^k−3·2^i)x + (2C−2^i) < 0.
```
The slope is never zero at a 100 occurrence. If the slope is negative, testing the least positive residue is an exact universal test for that address. If no 100 address has negative slope, none of the finitely many addresses can cover arbitrarily large lifts, so their union cannot cover the whole class. The table distinguishes an all-lifts certificate from eventual scope; in this census those two counts agree, since every retained class with at least one negative-slope address already has a universal address.

| Shortcut depth | Nondescending classes with no 111 | Entirely certified by a 100 join | Residual |
| ---: | ---: | ---: | ---: |
| 12 | 2 | 0 | 2 |
| 27 | 22 | 3 | 19 |
| 30 | 59 | 15 | 44 |
| 40 | 409 | 128 | 281 |
| 50 | 3,752 | 1,386 | 2,366 |
| 64 | 74,130 | 29,348 | 44,782 |

The depth-64 reduction of roughly 39.6% uses no inverse word beyond one odd step. It is a one-pattern reduction, not the full [joint ternary reverse compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md), and it neither extends the square-join exclusions nor implies Collatz.

## Replay

```js
function tested(N){
 const p=[1n],q=[1n];for(let n=1;n<=N;n++){p.push(p.at(-1)*3n);q.push(q.at(-1)*2n);}
 let A=[{x:0n,c:0n,k:0,r:0,g:false,h:false}];
 for(let n=1;n<=N;n++){
  let B=[];
  for(const {x,c,k,r,g,h,bits} of A)for(let b=0;b<2;b++){
   if(b&&r===2)continue;
   const K=k+b;if(p[K]<=q[n])continue;
   // Choose bit n-1 of residue so T^(n-1)(x) has parity b.
   const v=(p[k]*x+c)/q[n-1];
   const X=x+q[n-1]*((v&1n)^BigInt(b));
   const C=b?3n*c+q[n-1]:c;
   const W=((bits||0)*2+b)&7;
   let G=g,H=h;
   if(n>=3&&W===4){
    // y=T^n, odd rival z'=(2y-1)/3, slope vs original seed 2*3^K/ (3*2^n).
    const D=2n*p[K]-3n*q[n], E=2n*C-q[n];
    const test=D*X+E<0n;
    if(D<0n&&test)G=true;
    if(D<0n)H=true;
   }
   B.push({x:X,c:C,k:K,r:b?r+1:0,g:G,h:H,bits:W});
  }A=B;
 }
 return [N,A.length,A.filter(x=>x.g).length,A.filter(x=>x.h).length,A.filter(x=>!x.h&&x.bits===4).length];
}
const observed=[12,27,30,40,50,64].map(tested);
const expected=[[12,2,0,0,0],[27,22,3,3,0],[30,59,15,15,0],[40,409,128,128,1],[50,3752,1386,1386,94],[64,74130,29348,29348,1073]];
if(JSON.stringify(observed)!==JSON.stringify(expected))throw Error(JSON.stringify(observed));
```
