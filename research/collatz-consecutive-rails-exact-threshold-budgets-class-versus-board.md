# Exact consecutive-rail thresholds: the class can cost less than the board

The [factored narrow-crop construction](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md) supplies distinct physical copies of every ordered threshold. The [logarithmic locator](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md) identifies the full board as a way to classify its alternating break label, but those two problems need not have identical optima.

Exact worst-case one-lie depths for the consecutive bank:

| Number G of scales | Class | Full board |
| --- | ---: | ---: |
| 2 | 5 | 5 |
| 3 | 6 | 6 |
| 4–6 | 7 | 7 |
| 7–11 | 8 | 8 |
| 12–20 | 9 | 9 |
| **21** | **9** | **10** |
| 22–32 | 10 | 10 |

Thus G=21 is the first separating case. A literal fixed bank needs 3(2G−1), or 123 at G=21, because each adjacent opposite-label pair requires three occurrences of its unique separating cut. The two adaptive depths are attained on the constructive subsequence on both rails, and are lower bounds in the sufficiently narrow threshold regime. They are not claims about parity readers on a density-one set of starts or about Collatz descent.

## Exact state and no-reread restriction

Track the disjoint sets A of boards consistent with no lie and B consistent with one lie. A threshold answer with truthful side S gives (A∩S,(B∩S)∪(A∖S)). At zero remaining depth the goal is either that A∪B has one parity or that it has at most one board. Try every threshold; a winning threshold must win in both possible answer branches. A threshold not splitting A∪B is unnecessary: on its common truthful answer the state stays identical, so remove that question and use the subtree for that answer. After three uses of any fixed threshold all boards on the opposite side of the majority are gone. Hence a useful threshold is never used more than three times on a path. The abstract minimax is physically realizable using three separate cells at every cut, with no cell reread.

For a volume pruning bound, pad a depth-d policy to d replies. Each board in A gives d+1 distinct transcripts, while each in B gives one. At a label-homogeneous terminal transcript at most two boards can remain: an answer gives either a lower or an upper bound on the ordered board. Allowing at most one violated bound leaves the union of at most two intervals (relax the strongest lower or strongest upper bound). If the remaining boards all have one alternating label then each interval has length at most one. For full-board recovery the cap is one. Thus the volume bound is sound even in an adaptive tree. The replay is exact, with labels indexed from zero.

## Node.js minimax and literal replay

```js
function solve(n,want="parity",low=0){
 const all=(1n<<BigInt(n))-1n,even=0x5555555555555555n,odd=0xaaaaaaaaaaaaaaaan,L=Array.from({length:n-1},(_,i)=>(1n<<BigInt(i+1))-1n),M=new Map; let calls=0;
 const p32=x=>{x=x>>>0;x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24);};
 const pc=x=>p32(Number(x&0xffffffffn))+p32(Number(x>>32n));
 function done(x){return want==="full"?(x&(x-1n))===0n:!(x&even)||!(x&odd);}
 function win(a,b,d){
  const u=a|b;if(done(u))return true;if(!d)return false;
  const vol=(d+1)*pc(a)+pc(b);if(vol>(want==="full"?1:2)*2**d)return false;
  const key=(a<<70n)|(b<<6n)|BigInt(d),w=M.get(key);if(w!==undefined)return w!==0;calls++;
  const Q=[];for(let i=0;i<L.length;i++){let l=L[i],r=all^l;if(!(u&l)||!(u&r))continue;
   let A=a&l,B=(b&l)|(a&r),C=a&r,D=(b&r)|(a&l);
   let x=d*pc(A)+pc(B),y=d*pc(C)+pc(D);Q.push([Math.max(x,y),i,A,B,C,D,x,y]);}
  Q.sort((a,b)=>a[0]-b[0]);
  for(const [,i,A,B,C,D,x,y] of Q)if(x>=y?win(A,B,d-1)&&win(C,D,d-1):win(C,D,d-1)&&win(A,B,d-1)){M.set(key,i+1);return true;}
  M.set(key,0);return false;
 }
 let d=low;while(!win(all,0n,d))d++;
 return {n,want,d,root:M.get((all<<70n)|BigInt(d)),calls,M,all,L};
}
const expected=[5,6,7,7,7,8,8,8,8,8,9,9,9,9,9,9,9,9,9,9,10,10,10,10,10,10,10,10,10,10,10];
for(let g=2;g<=32;g++){
 const a=solve(2*g),b=solve(2*g,"full");
 if(a.d!==expected[g-2]||b.d!==expected[g-2]+(g===21?1:0))throw Error("depth");
}
const T=solve(42,"parity",9);
let checked=0,max=0;
for(const rail of [297n,1227n]){
 const u=153600000n,C=1536n*22n-rail;
 const s=BigInt(Math.floor(Math.sqrt(Number(C)))+1),q=s*s,m=u*u-C;
 const D=Array.from({length:42},(_,i)=>1536n*BigInt(i>>1)+12n*BigInt(i%2));
 const pools=Array.from({length:41},()=>[]);
 for(let h=1n;h<s*BigInt(Math.ceil(Math.sqrt(Number(C))));h++){
  const z=q*C-h*h;if(z<=0n)break;
  for(let i=0;i<41;i++)if(pools[i].length<3&&q*D[i]<z&&z<q*D[i+1])
   pools[i].push((s*u-h)*(s*u+h));
 }
 if(pools.some(x=>x.length!==3))throw Error("missing physical copy");
 const even=0x5555555555555555n,odd=0xaaaaaaaaaaaaaaaan;
 for(let target=0;target<42;target++)for(let corrupt=0;corrupt<=T.d;corrupt++){
  let a=T.all,b=0n,d=T.d,step=0;const used=Array(41).fill(0);
  while(((a|b)&even)&&((a|b)&odd)){
   const j=T.M.get((a<<70n)|(b<<6n)|BigInt(d))-1;
   if(!(j>=0))throw Error("missing policy");
   const x=pools[j][used[j]++],rem=x%(m+D[target]);
   let answer=((x-rem)&1n)===(q&1n);
   if(answer!==(target<=j))throw Error("physical threshold");
   if(corrupt===++step)answer=!answer;
   const mask=answer?T.L[j]:(T.all^T.L[j]);
   b=(b&mask)|(a&(T.all^mask));a&=mask;d--;
  }
  if(!((a|b)&(1n<<BigInt(target))))throw Error("candidate lost");
  max=Math.max(max,step);checked++;
 }
}
if(checked!==840||max!==9)throw Error("physical replay");
console.log(checked,max);
```
