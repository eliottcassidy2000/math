# The four strict span-150 Gilbreath tapes through three billion

The [strict minimum span-150 pair](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md), and its reflection, give four concrete half-offset tapes. I checked these four tapes at every prime start with the ending site at most 3,000,000,000. The numbers of all-eight-marked-prime placements were 41,64,58,51 (214 total), respectively in the order A,B,reflection(A),reflection(B) shown below. **Every one has an intervening prime.** This is targeted: it says nothing about strict pairs at larger spans, and does not contradict the [span-65 actual pair with a tie](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md).

## Exact sieve replay (odd half-indices)

~~~js
const N=3_000_000_000,S=1<<21,Q=15015;
const H=[[0,1,25,36,124,142,145,150],[0,1,22,40,121,144,145,150]];
H.push(...H.map(a=>a.slice().reverse().map(x=>150-x)));
const C=new Uint8Array(1+Math.floor(Math.sqrt(N))), pivots=[];
for(let p=3;p<C.length;p+=2)if(!C[p]){
 pivots.push(p);
 if(p*p<C.length)for(let j=p*p;j<C.length;j+=2*p)C[j]=1;
}
const primeSmall=n=>n===2 || (n>2 && n%2===1 && !pivots.some(p=>p*p<=n && n%p===0));
const marks=H.map(a=>[2,3,5,7,11,13].filter(n=>a.every(x=>primeSmall(n+2*x))).length);
const hits=H.map(()=>[]);
if(marks.some(Boolean))throw Error('Recheck exceptional small starts');
const residues=H.map(a=>Array.from({length:Q},(_,i)=>i)
 .filter(i=>[3,5,7,11,13].every(p=>a.every(x=>(2*(i+x)+1)%p))));
const flags=new Uint8Array(S+150), M=Math.floor((N-1)/2);
for(let lo=7;lo+150<=M;lo+=S){
 const end=Math.min(S,M-lo-149), len=end+150, max=2*(lo+len-1)+1;
 flags.fill(0);
 for(const p of pivots){
  if(p*p>max)break;
  let z=Math.max((p*p-1)/2,lo),t=(z-(p-1)/2)%p;
  if(t)z+=p-t;
  for(let j=z-lo;j<len;j+=p)flags[j]=1;
 }
 for(let m=0;m<H.length;m++){
  const pat=H[m],rm=lo%Q;
  for(const h of residues[m]){
   let i=h-rm;if(i<0)i+=Q;
   for(;i<end;i+=Q){
    if(pat.some(x=>flags[i+x]))continue;
    marks[m]++;
    let ok=true;
    for(let j=1;j<150;j++)if(!flags[i+j]&&!pat.includes(j)){ok=false;break;}
    if(ok)hits[m].push(2*(lo+i)+1);
   }
  }
 }
}
if(marks.join()!=='41,64,58,51'||hits.some(a=>a.length))throw Error(JSON.stringify({marks,hits}));
~~~
