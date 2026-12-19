# Endpoint 151 is minimal for the width-ten third-moment all-prime alias

With only the initial entries **2,3** pinned, the least possible common endpoint of width-ten increasing prime rows with the same comparison signs, ties, parity, and positional gap moments 0 through 3, but respective apices 1 and 3, is **151**. A witness is
```
2,3,11,19,29,71,83,97,139,151
2,3,11,19,31,67,83,101,137,151
```
The two rows have apices 1 and 3 in that order. They are all-prime but **not consecutive**. The [width-ten obstruction](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) already rules out smaller widths even synthetically. This new minimum is for the endpoint at width ten, and uses no restriction on the movement stencil. In contrast, previous minima of [233 with five pins and 179 with the same rank-one stencil](https://github.com/eliottcassidy2000/math/blob/ed4f1378b6673cb40794703d7bc250c7a022a176/research/gilbreath-third-moment-width-ten-minimum-terminal-pinned-five.md) are correct within their respective classes.

## Exact search

At a fixed endpoint, equality of gap moments 0 through 3 is equivalent to equality of the three top-entry moments of degrees 0,1,2 on the seven interior entries: moment zero on gaps is the span; summation by parts transforms each of the other three into polynomials of successively increasing degrees 0,1,2, with nonzero leading coefficients and fixed boundary terms. Parity is automatic because both rows begin with 2 and all subsequent primes are odd.

In increasing order of endpoint, enumerate every choice of seven increasing primes between 3 and that endpoint. Retain only apices 1 and 3 and key each by the three integer moments and all 45 ternary comparison signs. Appending a new entry exposes just the new right-edge signs; all old triangle entries are unchanged. The signs are stored in three exact integer chunks of at most 18 trits each. A key is not a lossy signature: matching keys enforce every comparison including zero, and all three moments. A single representative per key is sufficient to detect the first opposite apex. The replay visits **18,156,204** rows through 151, including **4,272,048** at endpoint 151, and encounters its first opposite-apex match there. These counts also equal the elementary binomial counts of all enumerated rows. No uniqueness claim is needed.

```js
function solve(cap){
 let P=[2,3];for(let j=5;j<=cap;j+=2)if(!P.some(p=>p*p<=j&&!(j%p)))P.push(j);
 const powers=Array.from({length:19},(_,i)=>3**i);
 let checked=0;
 for(let t=9;t<P.length;t++){
  const end=P[t],bank=new Map(),found=[];let count=0;
  const row=[2,3],E=Array.from({length:11},()=>new Int16Array(10));E[2][0]=3;E[2][1]=1;
  function walk(k,begin,l,h,mo0,mo1,mo2){
   const s=E[k],e=E[k+1];
   for(let j=k===9?t:begin;j<=(k===9?t:t-9+k);j++){
    let x=P[j],u=x,L=l,H=h,o=k*(k-1)/2;e[0]=x;
    for(let d=0;d<k;d++){
     let D=u-s[d],b=D>0?2:D<0?1:0;
     let p=o+d;if(p<18)L+=b*powers[p];else if(p<36)H+=b*powers[p-18];
     u=Math.abs(D);e[d+1]=u;
    }
    if(k<9){row[k]=x;walk(k+1,j+1,L,H,mo0+x,mo1+k*x,mo2+k*k*x);continue;}
    count++;
    if(u!==1&&u!==3)continue;
    let K=mo0+","+mo1+","+mo2+","+L+","+H+",",J=0;
    // Remaining signs are the final nine comparisons (triangular ranks 36..44).
    let y=x;for(let d=0;d<9;d++){let D=y-s[d];J+=powers[d]*(D>0?2:D<0?1:0);y=Math.abs(D);}
    K+=J;
    let old=bank.get(K);
    if(old&&old[0]!==u)found.push([[...old[1],end],[...row,end]]);
    else if(!old)bank.set(K,[u,row.slice()]);
   }
  }
  walk(2,2,2,0,0,0,0);checked+=count;
  if(found.length)return {end,found,checked,count};
 }
 return {checked};
}
const r=solve(151);
if(r.end!==151||r.checked!==18156204||r.count!==4272048)throw Error(JSON.stringify(r));
const A=[2,3,11,19,29,71,83,97,139,151],B=[2,3,11,19,31,67,83,101,137,151];
const tri=v=>{let a=v,sign=[];
 while(a.length>1){let d=a.slice(1).map((x,i)=>x-a[i]);sign.push(d.map(Math.sign));a=d.map(Math.abs);}
 return {a:a[0],sign};};
const x=tri(A),y=tri(B);
if(x.a+y.a!==4||x.a===y.a||JSON.stringify(x.sign)!==JSON.stringify(y.sign))throw Error();
for(let j=0;j<=3;j++)if(A.slice(1).reduce((v,a,i)=>v+(a-A[i]-B[i+1]+B[i])*i**j,0))throw Error();
if([...A,...B].some(a=>{for(let p=2;p*p<=a;p++)if(a%p===0)return true;return false;}))throw Error();
```

The use of shared signs as a named register has the same purpose as the [signed integer lift](https://github.com/eliottcassidy2000/math/blob/b241846a9f6e0f4fc9c5924f3a2a726a4e005017/research/gilbreath-full-signed-triangle-integral-lift.md): it separates a true structural ambiguity from two unmatched local sheets. The remaining condition is actual consecutiveness.