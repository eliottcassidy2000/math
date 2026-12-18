# Packed Rule 90 certifies every odd lowering inside the last prime gap through 100 million

**Finite exact.** Let q<p≤100,000,000 be consecutive odd primes. In the leading prefix through q, replace the final p by any odd integer x with q<x≤p. Every resulting leading apex is 1 over the checked range: **44,238,540 strict lowered replacements**, plus **5,761,453 true endpoints** (p≥5). This imposes no residue condition and no sign reads. The last checked prime was 99,999,989. The exact interval enters the permanently binary region by row **175**, with worst endpoint 93,688,457, preceded by 93,688,447. The distinct width-one record is row 161 at 20,831,533. These depths use row 1 for the first gap.

This extends [the 10-million interval experiment](https://github.com/eliottcassidy2000/math/blob/1f1f7fc3d9f74363ec2d12400ebe5fd2a727972b/research/gilbreath-lower-odd-terminals-ten-million-unbounded-depth.md). Its no-fixed-depth result applies to the same family; the finite record is not proposed as a bound for later primes. Nor does this test modify an interior label or allow a terminal beyond the next true prime.

## Maintain the full height interval only until it goes binary

Work in units of half-gaps along the right diagonal until its last comparison against the historical leading 1. The candidate starts are exactly the contiguous integer interval [1,(p−q)/2]. Each old right-diagonal driver a maps the moving interval by x↦|x−a|, exactly; no holes are lost by clipping or reflecting its endpoints. Keep the true next diagonal alongside the candidate interval. Once the interval lies in {0,1} **and the remaining old drivers are binary**, it cannot leave that set. All later unseen even rows inherit this invariant from the preceding prime prefix. The final comparison is |2x−1|=1. The short initial prefixes are checked without compression. The finite cap is 256; the program aborts rather than extrapolates if the exact interval fails to enter the binary region in time.

The reduction is not “compute Rule 90 on the whole prime table.” Keep enough exact integer cells to certify the transition and record the deepest nonbinary cell of the true diagonal. In the certified binary suffix only, |x−a|=x XOR a. Updating a new diagonal is a *prefix XOR scan of the old drivers*, with the one-bit carry entering from the last exact cell. On a 32-bit word, the scan is the product of operations `w ^= w << b` for b=1,2,4,8,16. Over F₂ this multiplies by (1+X)(1+X²)…(1+X^16)=1+X+⋯+X^31, modulo X^32. Incoming carry complements the resulting word if set; the final bit becomes the next carry. Hence this saves arithmetic without introducing any ambiguity, and the stopping boundary is certified by heights, not residues. At 100 million there are 132,361,292 scalar-prefix rows in the long-prefix phase and 44,766,243 32-bit suffix updates. The longest records through 10 million agree with the scalar scan; through 50 million the packed data give 21,998,862 strict alternatives and a permanent-binarity record of 165.

Related mechanisms: the [signed Rule 90 gate-transport note](https://github.com/eliottcassidy2000/math/blob/1af7f4b67bef1180963987a7d97f0211b7bd4256/research/gilbreath-signed-rule90-second-bit-gate-transport.md) indicates why one must keep integer comparisons before the binary chamber; the [odd-reflection shell sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/82d4b374c0b51cec5320afb7b6bba550c5b664a7/abstract-concepts/odd-reflection-signed-edges-nested-node-shells-and-gram-bits.md) gives an independent first-difference/prefix-sum pair, and the [inverse order-wrap obstruction](collatz-0110-inverse-seam-first-order-wrap-and-sharp-depth-eight.md) keeps a boundary state across overlap rather than assuming locally cheapest choices glue.

## Replay

```javascript

function packed(top,K=256){
 const sieve=new Uint8Array(top+1);
 for(let p=2;p*p<=top;p++)if(!sieve[p])for(let j=p*p;j<=top;j+=p)sieve[j]=1;
 const primes=[2,3];let p=3;const W=(K>>5)+1;
 let A=new Int32Array(K+1),B=A.slice(),U=new Uint32Array(W),V=U.slice(),old=null;
 let width=[0],late=[0],alternatives=0,checked=0,q=3,hA=0,arith=0,word=0;
 for(let t=2;t<K+3;t++){
   if(t===2){old=[3,1];continue;}
   do{p+=2;}while(p<=top&&sieve[p]);if(p>top)throw Error("small top");
   primes.push(p);let lo=1,hi=(p-q)/2,first=(lo===hi?1:0),last=(hi>1?1:0),now=[p],x=p;
   for(let j=0;j<old.length;j++){x=Math.abs(x-old[j]);now.push(x);
     if(j===0||j===old.length-1)continue;
     const d=old[j]/2;
     if(hi<=d){const t=d-lo;lo=d-hi;hi=t}else if(lo>=d){lo-=d;hi-=d}else{hi=Math.max(hi-d,d-lo);lo=0}
     if(hi>1)last=j+1;if(!first&&hi-lo<=1)first=j+1;
   }
   if(hi>1||x!==1)throw Error("prefix");
   if(first>width[0])width=[first,q,p];if(last+1>late[0])late=[last+1,q,p];
   checked++;alternatives+=(p-q)/2-1;q=p;old=now;
 }
 for(let j=1;j<=K;j++){const v=old[j]/2;A[j]=v;if(v>1)hA=j;else if(v)U[j>>5]|=1<<(j&31);}
 for(p=q+2;p<=top;p+=2)if(!sieve[p]){
   V.fill(0);let lo=1,hi=(p-q)/2,x=hi,j=1,hB=0,last=hi>1?1:0,first=hi-lo<=1?1:0;
   alternatives+=hi-1;B[1]=x;if(x>1)hB=1;else if(x)V[0]|=2;
   while(j<=hA||hi>1){
     if(j===K)throw Error("cutoff "+p);
     const d=j<=hA?A[j]:(U[j>>5]>>>(j&31))&1;
     if(hi<=d){const t=d-lo;lo=d-hi;hi=t}else if(lo>=d){lo-=d;hi-=d}else{hi=Math.max(hi-d,d-lo);lo=0}
     x=Math.abs(x-d);j++;B[j]=x;
     if(x>1)hB=j;else if(x)V[j>>5]|=1<<(j&31);
     if(hi>1)last=j;if(!first&&hi-lo<=1)first=j;
   }
   arith+=j;
   if(!first)first=j;
   if(first>width[0])width=[first,q,p];
   if(last+1>late[0])late=[last+1,q,p];
   let k=j+1;
   for(;k<=K&&(k&31);k++){x^=(U[(k-1)>>5]>>>((k-1)&31))&1;V[k>>5]|=x<<(k&31);}
   for(;k<=K;k+=32){
     const i=k>>5;let w=(U[i]<<1)|(U[i-1]>>>31);
     w^=w<<1;w^=w<<2;w^=w<<4;w^=w<<8;w^=w<<16;if(x)w=~w;
     V[i]=w;x=w>>>31;word++;
   }
   const t=A;A=B;B=t;const w=U;U=V;V=w;hA=hB;q=p;checked++;
 }
 return {checked,alternatives,lastPrime:q,width,late,arith,word};
}
const v=packed(100000000);
if(v.checked!==5761453||v.alternatives!==44238540||v.lastPrime!==99999989||
 String(v.width)!=='161,20831323,20831533'||String(v.late)!=='175,93688447,93688457')throw Error('census');
console.log(v);
```
