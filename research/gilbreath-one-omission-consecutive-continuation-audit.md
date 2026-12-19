# One omitted prime followed by genuine consecutive appends

[Weil’s finite jump test](https://github.com/eliottcassidy2000/math/blob/bce9130229d7d8fb78661bf3f929e32016dfa599/research/weil-gilbreath-anchored-prime-jump-two-omission-hole.md) tests the new guard immediately after a cold jump. Here omit exactly one odd prime and then keep *every* subsequent prime, to see whether the admissible edge or the actual wall can break later. For each true consecutive prefix endpoint p in range, omit its next prime. The four initially hot attempts are 3→7, 5→11, 7→13 and 19→29, each creating half-gap apex 2 immediately; none is a cold omission. Every other tested omission remained cold throughout its run and never acquired a positive guard hole. Zero-only holes are not ruled out.

| Old p bounded by | Endpoint window | Tested attempts | Checked appends (including rejected first steps) |
|---:|---|---:|---:|
| 1,000 | every subsequent prime through 10,000 | 167 | 185,990 |
| 10,000 | omission jump and 512 further genuine appends | 1,228 | 627,916 |

In the second run the sieve through 50,000 supplies every required successor. This does not prove anything at later depths, and it does not apply to a second deletion; Weil’s 53→61→71→73 witness uses two omissions.

```js

function audit(N,P,R){
 const sieve=new Uint8Array(N+1).fill(1);sieve[0]=sieve[1]=0;for(let i=2;i*i<=N;i++)if(sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=0;
 const ps=[];for(let i=3;i<=N;i+=2)if(sieve[i])ps.push(i);
 const base=new Uint16Array(ps.length),m=new Uint16Array(ps.length);
 let checks=0,jumps=0,holes=0,first=[];const hot=[];
 function step(b,k,h){let a=h;for(let j=0;j<k;j++){const t=b[j];b[j]=a;a=Math.abs(a-t);}b[k]=a;return a}
 for(let i=0;ps[i]<=P&&i+2<ps.length;i++){
  const h=(ps[i+2]-ps[i])/2;m.set(base.subarray(0,i));let k=i;
  let count=0;jumps++;
  for(let j=i+2;j<ps.length&&count<=R;j++,count++){
   const hg=j===i+2?h:(ps[j]-ps[j-1])/2;
   const res=step(m,k++,hg);checks++;
   if(res>=2){hot.push([ps[i],ps[i+1],ps[i+2],ps[j],res,count]);break}
   let t=k-1,K=1;for(;t>=0;t--){const b=m[t];if(b>K)break;K+=b;}
   if(t>=0){let M=K;for(let q=0;q<=t;q++)M+=m[q];const hole=M-2*K-1;if(hole>0){holes++;if(first.length<12)first.push([ps[i],ps[i+1],ps[j],hole,count]);}}
  }
  if(step(base,i,(ps[i+1]-ps[i])/2)>1)throw Error("genuine");
 }return {checks,jumps,holes,first,hot}
}

const a=audit(10000,1000,10000),b=audit(50000,10000,512);
const h=[[3,5,7,7,2,0],[5,7,11,11,2,0],[7,11,13,13,2,0],[19,23,29,29,2,0]];
if(a.checks!==185990||b.checks!==627916||a.holes||b.holes||
 JSON.stringify(a.hot)!==JSON.stringify(h)||JSON.stringify(b.hot)!==JSON.stringify(h))throw Error("audit");
console.log(a,b);
```
