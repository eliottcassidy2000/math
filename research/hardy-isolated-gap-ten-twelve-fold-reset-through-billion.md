# Isolated gap ten: exact actual-prime reset depth through one billion

For consecutive prime windows beginning above 7 and ending at most 10^9, with ordinary gaps at most 10 and at most one gap ten in each length-19 subwindow (and at most one in the whole window if it is shorter), the twelfth half-gap difference row is binary. It is the first universally binary row in this range: there are two depth-11 cones with apex 2. This strengthens the range of the [depth-11 actual-prime witness search](https://github.com/eliottcassidy2000/math/blob/fa4e919dcb230e1dc67c1e48cd2855b543e891e2/research/gilbreath-isolated-gap-ten-binary-reset-at-depth-eighteen.md), but not its universal depth-18 bound. [The separate two-template sieve](https://github.com/eliottcassidy2000/math/blob/3cd9a778cac035074f497cf91aab1db35348fb77/research/gilbreath-isolated-gap-ten-depth-seventeen-through-ten-trillion.md) reaches farther at depth 17 only.

An odd segmented sieve enumerated exactly 50,847,534 primes through 10^9. Keep the eligible suffix since the most recent larger gap and after the second-most-recent gap ten. Cones without a ten are binary by the [cap-eight theorem](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md); the rest can be folded directly. For depths 11 through 18 respectively the counts with one ten were 42, 18, 7, 1, 0, 0, 0, 0. Both hot cones have the same physical ten and overlap in eleven of their twelve half-gaps:

    1225061 .. 1225127 : 3 3 3 4 3 2 1 5 1 3 3 2
    1225067 .. 1225129 :   3 3 4 3 2 1 5 1 3 3 2 1

All later rows follow Pascal XOR. This is an exhaustive finite endpoint statement with the one-ten condition, not a distributional result or the Gilbreath prime-2 claim.

```js
console.log((() => {
const N=1000000000,B=1<<19,L=Math.floor(Math.sqrt(N)), comp=new Uint8Array(L+1), base=[];
for(let i=3;i<=L;i+=2)if(!comp[i]){base.push(i);for(let j=i*i;j<=L;j+=2*i)comp[j]=1;}
let last=2,primeCount=1,row=[],starts=[],count=Array(19).fill(0),hot=Array(19).fill(0),first={}, hits=[];
for(let lo=3;lo<=N;lo+=2*B){
 const hi=Math.min(lo+2*(B-1),N-1), A=new Uint8Array((hi-lo)/2+1);
 for(const p of base){if(p*p>hi)break;let s=Math.max(p*p,Math.ceil(lo/p)*p);if(!(s&1))s+=p;for(let x=(s-lo)/2;x<A.length;x+=p)A[x]=1}
 for(let i=0;i<A.length;i++)if(!A[i]){
  const x=lo+2*i,g=(x-last)/2;primeCount++;
  if(g>5||last<=7){row=[];starts=[]}
  else {
   if(g===5){const j=row.lastIndexOf(5);if(j>=0){row=row.slice(j+1);starts=starts.slice(j+1)}}
   row.push(g);starts.push(last);
   if(row.length>19){row.shift();starts.shift()}
   for(let d=11;d<=18&&d<row.length;d++){
    const a=row.slice(-d-1);if(!a.includes(5))continue;
    count[d]++;for(let k=d;k>=1;k--)for(let j=0;j<k;j++)a[j]=Math.abs(a[j]-a[j+1]);
    if(a[0]>1){hot[d]++;hits.push([d,starts.at(-d-1),x,row.slice(-d-1),a[0]]);first[d]??=[starts.at(-d-1),x,row.slice(-d-1),a[0]]}
   }
  }
  last=x;
 }
}
return {N,primeCount,count:count.slice(11),hot:hot.slice(11),first,hits};
})());
```
