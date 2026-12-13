# A203069: the fifth consecutive unread-prime pair

The fifth pair is **8,756,029,566,533 and 8,756,029,566,539**, at center 8,756,029,566,527. Both numbers occur in A203069; neither is queried for primality. This extends the [fourth-pair census](https://github.com/eliottcassidy2000/math/commit/483954e80d9769bbe623b9d7eec8dab85ade95a4) and the [independent exclusion through six trillion](https://github.com/eliottcassidy2000/math/commit/07f74005614d43550cf3d0978481743ff6265701).

From just above the fourth center through the fifth, the ordered wheel through 29 visits 101,518,768 centers, of which 41,103 pass through prime 997. There are exactly two eleven-prime cores in the interval:

| Center | Left collar | Right collar |
|---:|---|---|
| 7,701,143,235,707 | Composite, divisible by 29 | Prime |
| 8,756,029,566,527 | Composite, divisible by 31 | Composite, divisible by 11 |

Thus the first core is rejected by the *opposite* collar to the sole rejected core between the third and fourth pairs. The fifth center is 4,247 mod 30,030: the small wheel certifies only the right collar. The search uses Miller–Rabin only to exclude composites, followed by complete trial division for every surviving candidate. All integer arguments are below 2^53; modular powers use BigInt. No infinitude is claimed.

```js
const A=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const ps=[];
for(let p=2;p<=997;p++)if(ps.every(q=>p%q))ps.push(p);
const mask=p=>{
  const t=new Uint8Array(p).fill(1);
  for(const h of A)t[((-h%p)+p)%p]=0;
  return t;
};
let R=[47], M=210;
for(const p of [11,13,17,19,23,29]){
  const t=mask(p), S=[];
  for(let j=0;j<p;j++)for(const r of R)
    if(t[(r+j*M)%p])S.push(r+j*M);
  R=S; M*=p;
}
const T=ps.filter(p=>p>29).map(p=>[p,mask(p)]);
function compositeWitness(n,a){
  let e=n-1n,s=0,x=1n;
  while(e%2n===0n){e/=2n;s++;}
  while(e){if(e%2n)x=x*a%n;a=a*a%n;e/=2n;}
  if(x===1n||x===n-1n)return false;
  for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return false;}
  return true;
}
const prime=n=>[2n,3n,5n,7n,11n,13n,17n]
  .every(a=>!compositeWitness(BigInt(n),a));
function trial(n){
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}

const previous=2722857425027, hi=8756029566527;
R.sort((a,b)=>a-b);
let visits=0,survive=0,hits=[];
outer:for(let base=Math.floor(previous/M)*M;base<=hi;base+=M)for(const r of R){
  const p=base+r;
  if(p<=previous||p>hi)continue;
  visits++;
  let good=true;
  for(const [q,t] of T)if(!t[p%q]){good=false;break;}
  if(!good)continue;
  survive++;
  if(A.every(b=>prime(p+b)) && A.every(b=>trial(p+b))) {
    hits.push([p,trial(p-36),trial(p-34)]);
    if(!hits.at(-1)[1]&&!hits.at(-1)[2])break outer;
  }
}
if(M!==6469693230||R.length!==108864||visits!==101518768||survive!==41103||
   JSON.stringify(hits)!==JSON.stringify([[7701143235707,false,true],[8756029566527,false,false]]))throw Error("result");
if((hi-36)%31||(hi-34)%11||(hits[0][0]-36)%29)throw Error("collars");
console.log({visits,survive,hits});

```
