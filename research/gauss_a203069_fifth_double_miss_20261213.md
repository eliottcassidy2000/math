# Fifth consecutive unread-prime pair in A203069

The fifth pair is **8,756,029,566,533 and 8,756,029,566,539**, at center p=8,756,029,566,527. Both numbers appear in A203069; neither primality bit is read. The collars p−36 and p−34 are divisible by 31 and 11 respectively and exceed those factors.

Start just after the [fourth center](https://github.com/eliottcassidy2000/math/blob/543ab9c57ea63aa0c87669cf22af9dc825bf72e5/research/a203069_fourth_double_miss_and_collar_asymmetry_20261213.md), 2,722,857,425,027. The [exact criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) reduces the search to 47 mod 210 with eleven prime core offsets. The following extension of [Hardy's CRT replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) visits 101,518,768 potential centers on the wheel through 29, 41,103 surviving all divisibility filters through 997. Among these there is exactly one earlier prime core, 7,701,143,235,707. Its first collar is composite (divisible by 29) but its second collar is prime. The fourth-to-fifth interval has just these two eleven-prime cores.

The arithmetic is exact: Number arguments and array residues are safe integers. The strong probable-prime checks are only used as compositeness filters, followed by full trial division for every accepted core and both its collars. Every core site in the interval exceeds 997, so divisibility screens cannot remove a prime. The sorted sweep visits each surviving CRT residue once per period.

## Replay (Node.js)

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

const hi=8756029566527,lo=2722857425027;
R.sort((a,b)=>a-b);
const bank=Float64Array.from(R), pmods=T.map(x=>x[0]), masks=T.map(x=>x[1]),lim=T.length;
let visits=0,survive=0;const hits=[];
outer:for(let base=Math.floor(lo/M)*M;base<=hi;base+=M){
  for(let i=0;i<bank.length;i++){
    const p=base+bank[i];if(p<=lo)continue;if(p>hi)break;
    visits++;
    let good=true;for(let j=0;j<lim;j++){if(!masks[j][p%pmods[j]]){good=false;break;}}
    if(!good)continue;survive++;
    if(A.every(b=>prime(p+b))&&A.every(b=>trial(p+b))){
      function factor(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return 0;}
      const f=[36,34].map(b=>factor(p-b));hits.push([p,f]);console.log({hits,visits,survive});if(f.every(Boolean))break outer;
    }
  }
}
console.log({hi,visits,survive,hits});
if(M!==6469693230 || R.length!==108864 || visits!==101518768 || survive!==41103 ||
   JSON.stringify(hits)!=="[[7701143235707,[29,0]],[8756029566527,[31,11]]]")
  throw Error("unexpected replay");
if(!A.every(b=>trial(hi+b)) || (hi-36)%31 || (hi-34)%11)
  throw Error("invalid fifth-pair witness");
console.log({fifthPair:[hi+6,hi+12],collars:[(hi-36)/31,(hi-34)/11]});

```
