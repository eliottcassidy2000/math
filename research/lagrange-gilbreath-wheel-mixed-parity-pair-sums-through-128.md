# Mixed-parity pair sums certify the Gilbreath wall without a common parity tape

On the same 262,144 consecutive-prime half-gaps from 3 to 3,681,151, the verifier needs only **1,999 adjacent pair sums and the exact magnitudes elsewhere**; it reads neither individual parity nor bands at the marked pairs. For each pair, every positive split giving a wheel-admissible midpoint (primes through 47) is allowed. Each pair allows both parities and the product contains more than 2^3438 completions. Every completion satisfies the normalized leading wall through depth 128, the odd-indexed binary lane and cap 2 at depth 110, and the fully binary row 128.

The point is that the row-110 parity tape now genuinely varies. At i=406 the actual endpoints 2801 and 2819 permit midpoint 2803 or 2809 under the wheel; the left half-gap is 1 or 4. When changing between opposite-parity choices, the interior pair's oriented Pascal perturbation is a shift of (1+X)^(t+1). At t=110 at least its leftmost bit survives truncation: the endpoint at i−110 is carried by raw gap i alone. The affected cones of different pairs do not intersect, so choosing one split of each parity gives at least 2^1999 distinct row-110 parity tapes. The [exact row-two bank](https://github.com/eliottcassidy2000/math/blob/d6664662171c985e45d17c6e667efb1acbd5fb2f/research/lagrange-gilbreath-no-parity-paired-sum-wheel-row-two.md) could drop the parity readings only when the wheel inferred a common parity. Here the certificate is not an exact-row or fixed-tape certificate: it checks the tail uniformly and replaces the need for a backward quota on one prescribed parity tape.

**Proof and replay.** Fix the marked starts with spacing at least 130. Every output cone through depth 128 intersects at most one marked pair. Check each pair’s legal splits in that pair’s local cone, checking any leading cell reached and the caps at both deadlines. This implies the whole product of possible choices is safe. To compute possible splits, recover the left prime position by adding measured sums or exact values, regardless of previously hidden midpoints, and use the smallest allowed split as the representative. Offline selection below uses the actual tape, as in [support packing](https://github.com/eliottcassidy2000/math/blob/af87fc1e6f5ec10b9ea7b3ff0e0796e327afd10e/research/shannon-gilbreath-row110-adaptive-pair-sum-support-packing.md); the independent certification pass then overwrites all hidden splits. Prime adjacency is used only to supply the actual instance, not to reject alternative completions. This is a finite robust seed-to-tail result only.

```js
function replay(){
const N=262144,D=128, F=new Uint8Array(3700000),p=[];
for(let i=3;p.length<=N;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
const raw=Int16Array.from(p.slice(1),(v,i)=>(v-p[i])/2), R=[raw];
for(let t=1;t<=D;t++)R.push(R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i])));
const lane=1;const height=(i,v)=>v>1;
if(R[D].some(v=>v>1)||R.some(r=>r[0]>1))throw Error("baseline");
const a=new Int16Array(D+4),b=new Int16Array(D+4);
function test(i,x,y){
 let A=a,B=b,lo=i,hi=i+1;A[0]=x;A[1]=y;
 for(let t=1;t<=D;t++){
  const r=R[t-1], l=Math.max(0,lo-1), h=Math.min(hi,r.length-2);
  for(let j=l;j<=h;j++){
   const u=j<lo?r[j]:A[j-lo],v=j+1>hi?r[j+1]:A[j+1-lo];
   const z=Math.abs(u-v);B[j-l]=z;
   if((j===0&&z>1)||(t===D&&height(j,z))||(t===110&&z>(j%2===lane?1:2)))return false;
  }
  let same=true;for(let j=l;j<=h;j++)if(B[j-l]!==R[t][j]){same=false;break;}if(same)return t;
  let prev=A;A=B;B=prev;lo=l;hi=h;
 } return D;
}


const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], out=[];
for(let i=128;i+1<N;i++){const s=raw[i]+raw[i+1],opts=[];
 for(let x=1;x<s;x++){const z=p[i]+2*x;if(Q.every(q=>z===q||z%q))opts.push(x);}
 if(!opts.some(x=>(x^opts[0])&1))continue;
 if(opts.every(x=>x===raw[i]||test(i,x,s-x)!==false)){out.push([i,p[i],p[i+1],p[i+2],s,opts]);i+=129;}
}

const g=R[0],groups=new Map(out.map(([i,,,,s])=>[i,s])), options=[];
let start=3;
for(let i=0;i<N;i++){
 if(!groups.has(i)){start+=2*g[i];continue;}
 const s=groups.get(i), opts=[];
 for(let x=1;x<s;x++){const z=start+2*x;if(Q.every(q=>z===q||z%q))opts.push(x);}
 if(!opts.some(x=>(x^opts[0])&1))throw Error("parity");
 g[i]=opts[0];g[i+1]=s-opts[0];options.push([i,s,opts]);start+=2*s;i++;
}
if(start!==3681151)throw Error("endpoint");
for(let t=1;t<=D;t++)R[t]=R[t-1].slice(1).map((v,i)=>Math.abs(v-R[t-1][i]));
if(R.some(r=>r[0]>1)||R[110].some((v,j)=>v>(j%2===1?1:2))||R[128].some(v=>v>1))throw Error("base");
let previous=-130;for(const [i,s,opts] of options){
if(i-previous<130)throw Error("spacing");previous=i;
for(const x of opts)if(test(i,x,s-x)===false)throw Error([i,x]);
}
return [out.length,options.reduce((a,v)=>a+Math.log2(v[2].length),0),out[0]];
}
const r=replay();if(r[0]!==1999||r[1]<=3438||r[2].join()!=="406,2801,2803,2819,9,1,4")throw Error(JSON.stringify(r));
```
