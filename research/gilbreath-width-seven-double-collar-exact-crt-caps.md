# Opposite next-step outcomes for the width-seven doubling collar

The sharp [sixteen-band width-seven collar](https://github.com/eliottcassidy2000/math/blob/4261e2e22f2d15bb2b200e878e39ab8cf3127e9a/research/gilbreath-safe-collar-sharp-exponential-components-and-odd-widths.md) has half-gaps (1,2,4,8,16,32,63). Its shortest locally admissible unsafe and safe extensions have exact CRT divisor caps **97 and 101**, respectively.

| Incoming half-gap | Adjoining output | Minimum divisor cap | Physical span |
|---:|---:|---:|---:|
| 1 | 5 (unsafe) | 97 | 254 |
| 6 | 0 (safe) | 101 | 264 |

The base half-offsets are (0,1,3,7,15,31,63,126), and append 126+x. The inverse folds at companions (0,1,3,7,15,31,63) give a first safe band [5,9]. The endpoint wheel has a unique phase at both 3 and 5; x=5 is blocked at 3, while x=6 passes the full wheel. The comparison here is for a wall placed beside the collar, not the wall anchored at prime 2.

## Exact composite covers

Use one allowed half-offset residue r modulo each odd prime p up to a cap, thereby placing the starting prime a at −2r mod p. A phase cannot touch any desired endpoint. The replay visits all possible nonredundant legal phases. It prunes when the sum of the remaining primes' maximum cover capacities is below the uncovered count, and merges choices that cover the very same still-uncovered set. It excludes cap 89 for x=1 and cap 97 for x=6. At 97 and 101 it finds legal full covers, independently verified by checking every unwanted half-offset. The two progressions have the same starting residue mod 30. The affine endpoint forms remain admissible: modulo a prime dividing the CRT modulus they all avoid zero, and primes outside it are larger than the number of forms.

The prime-tuples conjecture would therefore give actual consecutive grafts with both outcomes. **No actual width-seven graft is claimed.** For each progression the first 2²² indices give no witness: after sieving through 2011, respectively 47,564 and 51,874 survive, and none passes strong base two on the first six forms.

Independently, a segmented sieve of the base eight endpoints below **500,000,000** found **22** all-prime endpoint hits and **no consecutive hit**. The closest starts at 356,962,157 and has six extra primes (physical offsets 24, 44, 60, 122, 156, 216). The scan is for the exact orientation above, not all possible fragmented collars.

## Exact replay

```js
function check(cap,E) {

 const X = Array.from({length:E.at(-1)-1}, (_,j)=>j+1).filter(x=>!E.includes(x)), P=[];
 for(let p=3;p<=cap;p+=2) if(P.every(q=>q*q>p||p%q)) P.push(p);
 const B=P.map(p=>Array.from({length:p},(_,r)=>E.some(x=>x%p===r)?null:X.filter(x=>x%p===r)));
 const counts=B.map(a=>Int16Array.from(a,b=>b?b.length:-1));
 const levels=counts.map(a=>{const b=new Int16Array(302);for(const v of a)if(v>=0)b[v]++;return b});
 const max=counts.map(a=>Math.max(...a)), live=new Uint8Array(302);
 const rem=P.map(p=>Uint8Array.from({length:302},(_,x)=>x%p));
 for(const x of X)live[x]=1;
 function move(i,x,d){
  live[x]+=d;
  for(let j=i+1;j<P.length;j++){
   const k=rem[j][x], c=counts[j][k];if(c<0)continue;
   levels[j][c]--;levels[j][c+d]++;counts[j][k]+=d;
   if(c+d>max[j])max[j]=c+d;
   else if(!levels[j][max[j]])max[j]--;
  }
 }
 let nodes=0;const solution=[];
 function visit(i,m){
  nodes++;
  if(!m){solution.length=i;return true;}
  if(i===P.length) return false;
  let s=0;for(let j=i;j<P.length;j++)s+=max[j];
  if(s<m) return false;
  const groups=Array.from({length:max[i]+1},()=>new Map());
  for(let r=0;r<P[i];r++){
   const k=counts[i][r];if(k<0||k<m-(s-max[i]))continue;
   const q=B[i][r].filter(x=>live[x]);groups[k].set(q.join(),q);
  }
  for(let k=max[i];k>=0;k--)for(const q of groups[k].values()){
  solution[i]=[P[i],q.length?q[0]%P[i]:counts[i].findIndex(v=>v===0)];
   for(const x of q)move(i,x,-1);
   if(visit(i+1,m-k)) return true;
   for(const x of q)move(i,x,1);
  }
  return false;
 }
 const found=visit(0,X.length);
 return [found,nodes,found?solution:[]];
}

function screen(E,n,W,K){
 const Z=new Uint8Array(K),P=[];
 for(let p=2;p<=2011;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 for(const p of P){const q=BigInt(p),w=Number(W%q),b=Number(n%q);if(!w)continue;
  let inv=1;while(inv*w%p!==1)inv++;
  for(const h of new Set(E.map(e=>(p-(b+2*e)%p)%p*inv%p)))for(let i=h;i<K;i+=p)Z[i]=1;
 }
 function strong(n){let x=1n,a=2n,d=n-1n,s=0;while(d%2n===0n){d/=2n;s++}
  for(;d;d>>=1n){if(d&1n)x=x*a%n;a=a*a%n;}
  if(x===1n||x===n-1n)return true;
  for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;
 }
 const count=Array(E.length+1).fill(0);
 for(let j=0;j<K;j++)if(!Z[j]){const a=n+BigInt(j)*W;count[0]++;for(let i=0;i<E.length&&strong(a+2n*BigInt(E[i]));i++)count[i+1]++;}
 return count;
}


function scan(N,start=3,step=1<<19){
 const P=[];for(let n=3;n*n<=N+2*step+1024;n+=2)if(P.every(q=>q*q>n||n%q))P.push(n);
 const E=[0,1,3,7,15,31,63,126], band=[[5,9],[11,15],[19,23],[25,29],[35,39],[41,45],[49,53],[55,59],[67,71],[73,77],[81,85],[87,91],[97,101],[103,107],[111,115],[117,121]];
 const B=new Uint8Array(step+512), mark=new Uint8Array(126);for(const e of E)mark[e]=1;
 const pat=Array.from({length:15},(_,i)=>i).filter(i=>E.every(x=>(i+x)%3!==0&&(i+x)%5!==1));
 let hits=0,min=[Infinity,[]],consecutive=[];
 for(let base=start;base<N;base+=2*step){
  B.fill(0);
  for(const q of P){let k=Math.max(Math.ceil(base/q),q);k+=1-k%2;
   for(let j=(q*k-base)/2;j<B.length;j+=q)B[j]=1;
  }
  const end=Math.min(step,Math.floor((N-1-base-252)/2)+1), shift=((base-3)/2)%15;
  for(const z of pat)for(let i=(z-shift+15)%15;i<end;i+=15){
    if(B[i]||B[i+126]||B[i+31]||B[i+63]||B[i+15]||B[i+7]||B[i+1]||B[i+3])continue;
    const a=base+2*i;hits++;let extra=0;for(let j=1;j<126;j++)if(!mark[j]&&!B[i+j])extra++;
    if(extra<=min[0]){if(extra<min[0])min=[extra,[]];if(min[1].length<30)min[1].push(a);}
    if(!extra){
      let x=1;while(i+126+x<B.length&&B[i+126+x])x++;
      if(i+126+x>=B.length)throw Error("increase next endpoint guard");
      consecutive.push([a,x,band.some(([l,h])=>l<=x&&x<=h)]);
    }
  }
 }
 return {N,start,hits,min,consecutive,pat};
}
const fixtures=[[1,[89,false,88977,[]],[97,true,1627065,[[3,2],[5,4],[7,2],[11,10],[13,12],[17,6],[19,9],[23,13],[29,9],[31,11],[37,4],[41,29],[43,32],[47,8],[53,8],[59,22],[61,27],[67,45],[71,46],[73,33],[79,18],[83,48],[89,52],[97,60]]]],[6,[97,false,2274836,[]],[101,true,890882,[[3,2],[5,4],[7,4],[11,6],[13,4],[17,10],[19,13],[23,12],[29,4],[31,4],[37,11],[41,14],[43,14],[47,40],[53,37],[59,52],[61,45],[67,36],[71,22],[73,42],[79,73],[83,75],[89,76],[97,21],[101,16]]]]];
const screenData=[{"x":1,"a":"1090956328507953595480603170501632207","W":"2305567963945518424753102147331756070","c":[47564,6656,940,131,21,1,0,0,0,0]},{"x":6,"a":"13958318293521743566691838123897464657","W":"232862364358497360900063316880507363070","c":[51874,6817,838,89,15,2,0,0,0,0]}];
for(const [x,lo,hi] of fixtures){
 const E=[0,1,3,7,15,31,63,126,126+x];
 for(const [p,ok,n] of [lo,hi]){const v=check(p,E);if(v[0]!==ok||v[1]!==n)throw Error("search");}
 const A=hi[3], obs=screenData.find(v=>v.x===x);
 if(A.some(([p,r])=>E.some(z=>z%p===r)))throw Error("blocked endpoint");
 for(let z=1;z<E.at(-1);z++)if(!E.includes(z)&&!A.some(([p,r])=>z%p===r))throw Error("uncovered site");
 let a=1n,W=2n;for(const [p,r] of A){const q=BigInt(p);while((a+BigInt(2*r))%q)a+=W;W*=q;}
 if(a.toString()!==obs.a||W.toString()!==obs.W||screen(E,a,W,2**22).join()!==obs.c.join())throw Error("CRT or progression scan");
 const fold=[63,31,15,7,3,1,0].reduce((v,c)=>Math.abs(v-c),x);
 if(fold!==(x===1?5:0))throw Error("wall step");
}
const result=scan(500000000);
if(result.hits!==22||result.min[0]!==6||result.min[1].join()!=="356962157"||result.consecutive.length)throw Error("base scan");
console.log("verified");
```
