# The 1,536-gap Gilbreath prefix has exact three-append cap 773

At the 1,536-gap checkpoint (the odd-prime half-gap tape from 3 to 12,917), [Neményi's one- and two-append caps](https://github.com/eliottcassidy2000/math/blob/53e33ef672550ab105dbcdac03f6bde8f349b965/research/nemenyi-gilbreath-exact-two-unseen-append-cutoff.md) were 819 and 790. The exact **three-append** common cap is **773**. Every triple of positive integer half-gaps at most 773 preserves the wall; (1,1,774) and (3,3,774) both produce wall height 2 on the third append.

## Exact certificate via interval pulls

Let A be the right driver diagonal of the original absolute-difference triangle. For first append z and second w construct B and C (the successive right diagonals) by B_0=z, B_(i+1)=|B_i−A_i|, C_0=w, C_(i+1)=|C_i−B_i|. For a third append the safe set is the inverse image of [0,1] under the folds driven by C. The pullback of [0,b] through |x−c| on x≥0 is [0,b+c] whenever c≤b. The inverse calculation verified this inequality at *every* pull for all 624,100 ordered pairs 1≤z,w≤790; there were no gaps in any of the third safe sets. Their minimum upper endpoint was 773, attained at exactly the two ordered pairs above. These pairs are themselves below 773. Thus the proof covers all permissible triples by interval propagation rather than enumerating triples, and gives the two sharp failures directly.

```js
const N=1536, primes=[];
for(let p=3;p<=15000;p+=2){
 let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break;}
 if(ok)primes.push(p);
}
if(primes[N]!==12917)throw Error('wrong prime prefix');
let row=primes.slice(1,N+1).map((p,i)=>(p-primes[i])/2), A=[];
while(row.length){
 if(row[0]>1)throw Error('base wall');
 A.push(row.at(-1)); row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
}
const B=new Int32Array(N+1), C=new Int32Array(N+2);
let best=Infinity, args=[];
for(let z=1;z<=790;z++){
 B[0]=z;for(let i=0;i<N;i++)B[i+1]=Math.abs(B[i]-A[i]);
 if(B[N]>1)throw Error('first wall');
 for(let w=1;w<=790;w++){
  C[0]=w;for(let i=0;i<=N;i++)C[i+1]=Math.abs(C[i]-B[i]);
  if(C[N+1]>1)throw Error('second wall');
  let b=1;
  for(let i=N+1;i>=0;i--){if(C[i]>b)throw Error('inverse hole');b+=C[i];}
  if(b<best){best=b;args=[];}if(b===best)args.push([z,w]);
 }
}
if(best!==773||JSON.stringify(args)!=='[[1,1],[3,3]]')throw Error('third cap');
```

This uses the exact rooted prime prefix and arbitrary synthetic appends. It does not give a three-append cutoff at the separate four-million-gap checkpoint or show the finite capacity renews indefinitely on actual primes.
