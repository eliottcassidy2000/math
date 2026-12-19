# One prime jump versus two on the anchored Gilbreath right edge

Start with the **actual** consecutive prefix 3,5,…,p, then jump to a larger prime q while remaining inside [1,M], the [complete cold interval on Erdős's moving right edge](https://github.com/eliottcassidy2000/math/blob/d5519c289d5fcb6976f58e8c3e368b0574e7ff94/research/erdos-gilbreath-anchored-right-edge-complete-interval-and-shortest-hole.md). Here M bounds the *half-gap*, and we only count jumps omitting at least one prime. Even a single jump can omit several primes.

* For p≤20,000 there are **278,648** such jumps. Not one produces a positive hole in the new shield. The only loss of the full interval, including zero, is 29→37 (omitting 31): the new safe set is [1,7], and the next actual prime 41 is cold.
* For two successive appends with exactly two total omissions and p≤2,500, the unique positive-hole case is **53→61→71**, omitting 59 and 67. Both appends are cold. The new maximum is 8 and its largest hole is **1**, so the actual next prime 73 hits the hole, giving half-gap apex 2 and full wall value 3. This is not a counterexample to Gilbreath: two actual primes were omitted.

The two-append census requires the first append to be nonconsecutive; if it is consecutive it just extends the real prefix, and the second append is a one-jump case already covered all the way through 20,000. The census does not claim anything about two omissions separated by an arbitrarily long run of genuine steps.

## Exact replay

For the first census, sieve through 25,000, keep the actual consecutive right edge separately, and test every prime q up to p+2M. Stop only after seeing a prime beyond that bound. If the new edge fails the complete interval check, test the actual successor directly against the new edge, rather than treating the failed full-interval test as a bad wall value.

```js

const N=20000,A=25000,P=new Uint8Array(A+1).fill(1);P[0]=P[1]=0;for(let i=2;i*i<=A;i++)if(P[i])for(let j=i*i;j<=A;j+=i)P[j]=0;
const ps=[];for(let i=3;i<=A;i+=2)if(P[i])ps.push(i);
const b=new Int32Array(ps.length),c=b.slice();
const run={count:0,bad:0,badPos:0,hot:0,records:[]};
for(let i=0;ps[i]<=N;i++){
 let M=1;for(let t=0;t<i;t++)M+=b[t];let j=i+2;
 for(;j<ps.length&&ps[j]<=ps[i]+2*M;j++){
  run.count++;let h=(ps[j]-ps[i])/2,a=h,S=1+h;c[0]=a;
  for(let t=0;t<i;t++){a=Math.abs(a-b[t]);c[t+1]=a;S+=a;}
  if(a>1)throw Error("not cold");
  let K=1,t=i;for(;t>=0;t--){if(c[t]>K)break;K+=c[t];}
  if(t>=0){run.bad++;const hole=S-2*K-1;if(hole>0)run.badPos++;
   const g=(ps[j+1]-ps[j])/2;let x=g;for(let w=0;w<=i;w++)x=Math.abs(x-c[w]);if(x>1)run.hot++;
   run.records.push([ps[i],ps[j],ps[j+1],j-i-1,h,hole,t,x]);}
 }
 if(j===ps.length)throw Error("need more primes");
 let a=(ps[i+1]-ps[i])/2;for(let t=0;t<i;t++){const v=b[t];b[t]=a;a=Math.abs(a-v);}b[i]=a;
}if(run.count!==278648||run.bad!==1||run.badPos||run.hot||JSON.stringify(run.records)!=='[[29,37,41,1,4,0,0,0]]')throw Error('audit');
console.log(run);
```

For the second census, the next two chosen indices have either jumps (2,2) or (3,1) from i, since there are two omissions and the first append is not consecutive. Test both by the literal folds, then test the real successor of the second chosen prime.

```js

const A=30000,P=[];
for(let n=3;n<=A;n+=2){let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){ok=false;break;}if(ok)P.push(n);}
function e(b,h){const c=[h];for(const y of b)c.push(Math.abs(c.at(-1)-y));return c}
function audit(b){let z=1,M=1+b.reduce((a,b)=>a+b,0);for(let j=b.length-1;j>=0;j--){if(b[j]>z)return [M,M-2*z-1];z+=b[j]}return [M,-1]}
let b=[],z={count:0,bad:0,badPos:0,oneHot:0,first:[],two:[]};
for(let i=0;P[i]<=2500;i++){
 let [M,oldHole]=audit(b);if(oldHole!==-1)throw Error("actual prefix"); 
 for(let j=i+2;P[j]<=P[i]+2*M;j++){const h=(P[j]-P[i])/2,c=e(b,h);if(c.at(-1)>1)throw Error("cold");z.count++;const [U,u]=audit(c);if(u>=0){z.bad++;if(u>0)z.badPos++;z.first.push([P[i],P[j],h,U,u]);}if(e(c,(P[j+1]-P[j])/2).at(-1)>1)z.oneHot++;}
 for(const [j,k] of [[i+2,i+4],[i+3,i+4]]){
  const c=e(b,(P[j]-P[i])/2),d=e(c,(P[k]-P[j])/2);if(c.at(-1)>1||d.at(-1)>1)continue;
  const [U,u]=audit(d),a=e(d,(P[k+1]-P[k])/2).at(-1);
  if(u>0||a>1)z.two.push([P[i],P[j],P[k],P[k+1],u,a,U]);
 }
 b=e(b,(P[i+1]-P[i])/2);
}
if(JSON.stringify(z.two)!=='[[53,61,71,73,1,2,8]]')throw Error('two appends');
console.log(z.two);
```

The [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinction here is the right edge's actual prime prefix, not just its endpoint. The [joint multiscale witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is the same mutated edge being used both to find the hole and to check the actual successor. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates a failed backward shield (which can concern only zero) from an actual wall failure. These are finite prime-prefix perturbation tests, not a uniform theorem on consecutive-prime gaps.
