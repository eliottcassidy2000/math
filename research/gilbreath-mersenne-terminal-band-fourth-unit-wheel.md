# Fourth-unit gaps in actual-prime Mersenne bands

Let M=2^k, k≥2. Suppose L consecutive half-gaps between actual primes, all prime vertices >19, satisfy g_i=1+M t_i with t_i≥0. Every **280** consecutive gaps contain a t_i≥4. The window drops to **271** unless k≡69 (mod 360). Thus this handles the four-letter cap 1, M+1, 2M+1, 3M+1 for sufficiently long bands, not the uncapped conjecture.

Follow the [third-unit wheel](https://github.com/eliottcassidy2000/math/blob/d67be294ae5b544838138d634786ed3e5930bcdb/research/gilbreath-mersenne-terminal-band-third-unit-exact-wheel.md), changing the light alphabet to t=0,1,2,3. Use u→u+2(1+Mt) on units modulo W. For W=15015, cycles survive precisely in exponents 8,9,21,33,51 mod 60. At W=255255=3·5·7·11·13·17 the graph is acyclic for all 120 exponent phases, with maximum longest path 604 (phase 69). Therefore threshold 605 already works above 17.

The 25 base phases with longest path >225 are the only ones that can affect a bound >225 after adding 19. For these 75 lifted phases, keep the topological order of the base wheel and add one nonzero mod-19 register. The five largest exact lifted path lengths are:

| k mod 360 | 69 | 237 | 33 | 29 | 177 |
|---|---:|---:|---:|---:|---:|
| longest light run | 279 | 270 | 258 | 255 | 254 |

All other lifted phases are ≤253 and the unlifted phases are ≤225. These are exact for the wheel, not existence claims about primes. Disjoint windows give at least floor(L/280) fourth-unit gaps, or floor(L/271) off the exceptional phase.

There is an immediate weighted consequence, with no independence assumption: the scaled toll sum(t_i) is the sum over positive levels of their superlevel counts. Twin gaps (t_i=0) cannot be consecutive above prime 3. Combining the second-unit window of at most eight and the third-unit window of at most 91 with this fourth-unit count gives
    sum(t_i) ≥ floor(L/2)+floor(L/8)+floor(L/91)+floor(L/280).
Use the sharper phase-specific windows where applicable. This is a necessary toll within the band, not a global bound on prime gaps.

## Replay

The wheel and CRT lifting routines below are from the linked third-unit computation; the final assertions are for the new alphabet. Lifting only the listed hard phases avoids scanning the whole raised wheel from scratch.

```js
function wheel(W,B){
  const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
  const states=[],allowed=new Uint8Array(W);
  for(let x=0;x<W;x++)if(gcd(x,W)===1){states.push(x);allowed[x]=1;}
  const q=new Int32Array(states.length), deg=new Uint8Array(W), dist=new Int32Array(W);
  let phase=0,M=1;const ans=[];
  do{
    const shifts=Array.from({length:B+1},(_,t)=>2*(1+M*t)%W); deg.fill(0);dist.fill(0);
    for(const x of states)for(const shift of shifts){let y=x+shift;if(y>=W)y-=W;if(allowed[y])deg[y]++;}
    let head=0,end=0,best=0;
    for(const x of states)if(!deg[x])q[end++]=x;
    while(head<end){const x=q[head++],d=dist[x]+1;for(const shift of shifts){let y=x+shift;if(y>=W)y-=W;if(!allowed[y])continue;if(d>dist[y])dist[y]=d;if(dist[y]>best)best=dist[y];if(--deg[y]===0)q[end++]=y;}}
    ans.push({phase,M,longest:end===states.length?best:null});
    phase++; M=2*M%W;
  }while(M!==1);
  return ans;
}
function lift(W,P,base,Mp,B){
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};const U=[],a=new Uint8Array(W);
 for(let x=0;x<W;x++)if(gcd(x,W)===1){U.push(x);a[x]=1;}
 const ds=Array.from({length:B+1},(_,t)=>2*(1+base*t)%W), dp=Array.from({length:B+1},(_,t)=>2*(1+Mp*t)%P);
 const inc=new Uint8Array(W),q=new Int32Array(U.length),D=new Int16Array(W*P);
 for(const x of U)for(const s of ds){let y=x+s;if(y>=W)y-=W;if(a[y])inc[y]++;}
 let end=0,head=0,best=0;for(const x of U)if(!inc[x])q[end++]=x;
 while(head<end){let x=q[head++];for(let t=0;t<=B;t++){let y=x+ds[t];if(y>=W)y-=W;if(!a[y])continue;for(let j=1;j<P;j++){let jj=j+dp[t];if(jj>=P)jj-=P;if(!jj)continue;const z=D[x*P+j]+1;if(z>D[y*P+jj])D[y*P+jj]=z;if(z>best)best=z;}if(--inc[y]===0)q[end++]=y;}}
 if(end!==U.length)throw Error("cyclic base");return best;
}
function pow2(k,p){let x=1;while(k--)x=2*x%p;return x;}
const base=wheel(255255,3);
if(base.length!==120||base.some(x=>x.longest===null)||Math.max(...base.map(x=>x.longest))!==604)throw Error("base wheel");
const hard=base.filter(x=>x.longest>225);
if(hard.length!==25)throw Error("phase cutoff");
const lifted=hard.flatMap(x=>[0,120,240].map(q=>[x.phase+q,lift(255255,19,x.M,pow2(x.phase+q,19),3)]));
lifted.sort((a,b)=>b[1]-a[1]);
if(JSON.stringify(lifted.slice(0,5))!==JSON.stringify([[69,279],[237,270],[33,258],[29,255],[177,254]]))throw Error("lifted wheel");
```
