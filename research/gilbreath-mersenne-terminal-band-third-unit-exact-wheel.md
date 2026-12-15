# A third-unit gap is forced in every 91-site Mersenne band

Extend the [capped terminal-band obstruction and mod-15 heavy-gap bounds](https://github.com/eliottcassidy2000/each-problem/blob/2e52a07e74ece44f67c7c436ca86e615ff5ed6de/gilbreath/mersenne-two-unit-terminal-band-fifteen-wheel.md). Let M=2^k, k≥2. Consider any block of L consecutive half-gaps of actual primes, all prime vertices >19, with g_j=1+Mt_j for t_j≥0. No distributional assumptions are needed.

**Third-unit read.** At least floor(L/91) of the gaps have t_j≥3, hence g_j≥3M+1. Unless k≡78 mod 360 there are at least floor(L/78) such gaps. These bounds come from exact directed acyclic path lengths in small-prime wheels, not density heuristics.

**Second-unit refinement.** For t_j≥2 the earlier mod-15 envelope has a sharpenable phase: at k≡6 mod 12 there is at least one such gap in every seven consecutive positions (rather than eight). Mod 105 leaves the old six/eight bounds in the other phases. For a single light block this latter local computation already tests every possibly obstructing prime: a word of at most seven gaps has at most eight vertices, and the next omitted prime after 7 is 11.

## Replayable certificate

Use the units modulo W as states. For alphabet t=0,…,B add the edge u→u+2(1+Mt) exactly when the target is a unit. Any real block using only these letters traces a directed walk. Kahn elimination simultaneously certifies absence of cycles and computes the exact longest directed path by updating the current successor length. For B=1, W=105, the maxima in k=0,…,11 are 5,7,7,5,5,7,6,5,5,7,7,5. For B=2, W=15015=3·5·7·11·13, all 60 phases are acyclic and the worst light run is 121. The smaller wheel 1155 still has a cycle at k=8 mod 60, so the third-unit assertion needs more than blindly reusing the lower wheel.

On W=255255=15015·17, over 120 phases, the only longest path lengths exceeding 73 occur at k=18 and 78, with lengths 90 and 121. Lift just those phases to the product with 19. The unit vertices now have one additional nonzero mod-19 residue; the graph still follows the projected topological order. For k=18,138,258 the exact lengths are 52,52,77, and for k=78,198,318 they are 90,55,69. All other phases are already ≤73 without the 19 condition. Thus the full wheel has sharp worst lengths 90 and 77 in the stated phase groups (sharp in the wheel). Partitioning disjoint consecutive windows of one more than the relevant maximum gives the claimed heavy counts. This argument only uses local admissibility. A wheel path need not be a real prime run.

The [archived reverse-Lucas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure) already excludes the anchored odd two-unit failure with no cap. The present result prices unanchored bands, or higher-toll routes only if they meet the same band hypothesis. See also the [normalized nineteen-wheel span slope](https://github.com/eliottcassidy2000/math/blob/b7285573964b8caaee5e61f5d84b9cf33280dd5a/research/gilbreath-terminal-nineteen-wheel-normalized-rotation-slope.md).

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
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq(wheel(105,1).map(x=>x.longest),[5,7,7,5,5,7,6,5,5,7,7,5])) throw Error("105");
const w=wheel(15015,2);
if(w.length!==60||w.some(x=>x.longest===null)||Math.max(...w.map(x=>x.longest))!==121)throw Error("13-wheel");
const w17=wheel(255255,2);
if(w17.length!==120||w17.some(x=>x.longest===null)||!eq(w17.filter(x=>x.longest>73).map(x=>[x.phase,x.longest]),[[18,90],[78,121]]))throw Error("17-wheel");
const rows=[18,138,258,78,198,318].map(e=>lift(255255,19,pow2(e,255255),pow2(e,19),2));
if(!eq(rows,[52,52,77,90,55,69]))throw Error("19 lift");
console.log("all phase maxima verified");
```
