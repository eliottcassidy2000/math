# The seventh eta fold has five strict exceptions

Continue the [fifth/sixth fold census](https://github.com/eliottcassidy2000/math/blob/290d5255c01653be572b653eafb217864803d4cd/research/gilbreath-eta-fifth-and-sixth-fold-comparison-exceptions.md). A fold-seven test compares the signed difference of neighboring depth-six cells in eight consecutive primes, all greater than 3 and below 2^64, before and after applying E(p)=(p²−1)/24. The entire strict exception list, with eta values unscaled, is:
```
7,11,13,17,19,23,29,31          +2 ->  0
41,43,47,53,59,61,67,71          −2 -> +1
43,47,53,59,61,67,71,73          +2 -> −1
47,53,59,61,67,71,73,79          −2 ->  0
103,107,109,113,127,131,137,139   +2 -> −4
```
The two middle reversals overlap in seven primes. The last contains three members of the marked quartet {101,103,107,109}, an archive cross-reference rather than an explanation.

Each depth-six parent has the two largest weights 10 and 10 in Pascal row five. The [common endpoint mass inequality](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) gives at most 5R² error per parent, or 10R² in their comparison, where R is the full span. A strict comparison's main term is at least 2H in absolute value. Hence P>(5/2)·49 G² suffices when all seven gaps are ≤G, since H≥2P and R≤7G. Using the same global 1550 cap as the earlier census gives a finite first cutoff. The regional sieve obtains a sharper cap 248 in that entire leftover range, then exactly checks 510,402 starts through 7,534,240. The replay's eta values are scaled by 24. This is not a result about the prime-2 wall.

```js
function scan(){
const G=1550,high=20*49*G*G/8,N0=Math.ceil(high)+7*G+20;
const M=new Uint8Array((N0>>1)+1);let prev=3,g=0,w=[];
for(let p=3;p<=N0;p+=2)if(!M[p>>1]){
 if(p*p<=N0)for(let k=p*p;k<=N0;k+=2*p)M[k>>1]=1;
 if(p-prev>g){g=p-prev;w=[prev,p]}prev=p;
}
const T=20*49*g*g/8,N=Math.ceil(T)+7*g+20;let A=[],bad=[],ct=0;
function fold(a){for(let n=a.length-1;n>=1;n--)for(let j=0;j<n;j++)a[j]=Math.abs(a[j+1]-a[j]);return a[0];}
for(let p=5;p<=N;p+=2)if(!M[p>>1]){
 A.push(p);if(A.length<8)continue;const C=A.slice();A.shift();if(C[0]>T)break;ct++;
 const b=C.slice(1).map((p,i)=>p-C[i]),d=C.slice(1).map((p,i)=>(p-C[i])*(p+C[i]));
 const x=fold(b.slice(1))-fold(b.slice(0,-1)),y=fold(d.slice(1))-fold(d.slice(0,-1));if(x&&Math.sign(x)!==Math.sign(y))bad.push([C,x,y]);
}
return {N0,g,w,T,N,ct,bad};
}
const r=scan();
if(r.g!==248||r.T!==7534240||r.ct!==510402||
 JSON.stringify(r.bad)!=="[[[7,11,13,17,19,23,29,31],2,0],[[41,43,47,53,59,61,67,71],-2,24],[[43,47,53,59,61,67,71,73],2,-24],[[47,53,59,61,67,71,73,79],-2,0],[[103,107,109,113,127,131,137,139],2,-96]]")throw Error(JSON.stringify(r));
```
