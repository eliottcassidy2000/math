# The sharp-gap induced eight-cycle needs exactly 27 extra CRT guards

The [cap-122 eight-site configuration](https://github.com/eliottcassidy2000/math/blob/977aefaa88ee895f418d2b9b3852905a9b2af41f/research/gilbreath-induced-eight-cycle-sharp-gap-cap-122.md) has half-slot offsets (0,6,24,48,109,145,175,181). To force every other odd slot composite by assigning one residue to each extra guard prime takes **exactly 27 extra primes**, after the free holes at 3,5,7. This concerns a single deterministic CRT preblocking system, not the minimum number of different prime divisors actually seen at an arbitrary starting point. The reversal has exactly the same budget.

A hole r at p means prescribing the full start as −2r mod p. The mandatory small primes leave holes 2 mod 3 and 2 mod 5, while 7 offers either 1 or 2. Each choice leaves 77 unmarked slots. The 27-prime witness uses hole 1 mod 7, 25 explicit small or medium guards, then singleton guards 191 and 193 for the final two uncovered sites 103 and 136, respectively. All are distinct primes and none touches a marked site.

## Exact reduction: extract the large hits, then match in colors

Suppose there is a preblocking bank of budget K. Make a sweep over the primes in increasing order. A selected hole becomes an *extracted* guard if it covers at least three slots not yet covered by extracted guards. Otherwise postpone it. Each postponed guard covers at most two of the final residual sites, since that set only decreases. There are finitely many possible extracted rows (those having some legal hole with at least three original hits). Sweep over exactly those rows, trying a legal high-gain hole or skipping the row. For pruning, give each future candidate prime its maximum possible marginal gain above two slots, ignoring overlaps. At least (77−2K) net gain is necessary for a solution.

At any surviving leaf, let n be the residual site count and k the remaining guard allowance. A solution uses at least n−k two-site hits with distinct prime labels, by assigning each covered site to one specific guard and allowing every other site its own private prime. Therefore solve a **colored matching** of size at least n−k on the residual sites. Its edges are pairs simultaneously hit by a legal hole at a non-extracted prime, colored by the prime; parallel edges of different colors are legal. In this matching test it is safe to allow even a pair from a hole hitting three or more residual sites: the pair grants only two designated assignments and the extra hit cannot invalidate the covering. A prime used for an extracted guard is never used again. An arbitrary private prime >181 handles each leftover site. This proves both soundness of a returned certificate and completeness of rejection. In particular, a plain uncolored matching is not enough for the lower bound.

Budget 26 fails in both hole branches: the two sweeps produce 608 and 9,677 residual instances that reach the colored matching check. The exact check and the explicit budget-27 certificate are below. This uses the same [two-hit matching principle](https://github.com/eliottcassidy2000/math/blob/8132485654735bdc07cf71283e31a8408292ca11/research/gilbreath-two-hit-primes-matching-reduction-and-residue-cycle.md), but only after extracting the actual high-multiplicity guards; no assumption about the order of their uses or an independent matching capacity is needed.

```js
const S=[0,6,24,48,109,145,175,181],H=181,P=[];for(let p=2;p<=H;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const holes=p=>[...Array(p).keys()].filter(r=>!S.some(x=>x%p===r));
const tab=Uint8Array.from({length:65536},(_,i)=>i.toString(2).replace(/0/g,"").length);
const pop=x=>{let n=0;for(;x;x>>=16n)n+=tab[Number(x&65535n)];return n};
function setup(h){
 const U=Array.from({length:H+1},(_,i)=>i).filter(x=>!S.includes(x)&&x%3!==2&&x%5!==2&&x%7!==h);
 const all=(1n<<BigInt(U.length))-1n;
 const R=P.filter(p=>p>7).map(p=>[p,holes(p).map(r=>{let mask=0n;for(let i=0;i<U.length;i++)if(U[i]%p===r)mask|=1n<<BigInt(i);return [r,mask,pop(mask)];}).filter(x=>x[2]>=2)]);
 return {U,all,R};
}
function veto(h,K){
 const {U,all,R}=setup(h);
 const T=R.map(([p,a])=>[p,a.filter(x=>x[2]>2)]).filter(z=>z[1].length),goal=U.length-2*K;
 let branches=0,leaves=0,states=0;
 function tail(m,k,used){
  const n=pop(m),need=n-k;if(need<=0)return true;
  const G=U.map(()=>[]);
  for(let i=0;i<R.length;i++){const [p,a]=R[i];if(used.includes(p))continue;
   for(const [r,b] of a){const x=b&m;if(pop(x)<2)continue;
    let V=[];for(let j=0;j<U.length;j++)if(x>>BigInt(j)&1n)V.push(j);
    for(let j=0;j<V.length;j++)for(let z=j+1;z<V.length;z++){G[V[j]].push([V[z],i]);G[V[z]].push([V[j],i]);}
  }}
  function dfs(m,h,v){
   states++;if(!h)return true;if(pop(m)<2*h)return false;
   let d=Infinity,i=-1,N=[];
   for(let j=0;j<U.length;j++)if(m>>BigInt(j)&1n){const a=G[j].filter(([k,l])=>(m>>BigInt(k)&1n)&&!(v>>BigInt(l)&1n));if(a.length<d){d=a.length;i=j;N=a;if(!d)break;}}
   m^=1n<<BigInt(i);
   for(const [j,k] of N)if(dfs(m^(1n<<BigInt(j)),h-1,v|1n<<BigInt(k)))return true;
   return dfs(m,h,v);
  }return dfs(m,need,0n);
 }
 function go(i,m,c,f,pick){
  branches++;if(c>K)return false;
  let b=f;for(let j=i;j<T.length;j++)b+=Math.max(0,...T[j][1].map(r=>pop(r[1]&m)-2));if(b<goal)return false;
  if(i===T.length){leaves++;return tail(m,K-c,pick);}
  for(const [r,b] of T[i][1]){const z=pop(b&m);if(z>2&&go(i+1,m&~b,c+1,f+z-2,[...pick,T[i][0]]))return true;}
  return go(i+1,m,c,f,pick);
 }
 const possible=go(0,all,0,0,[]);console.log(h,K,possible,branches,leaves,states);
 if(possible)throw "unexpected";
}
veto(1,26);veto(2,26);
const bank=[[11,9],[13,1],[17,3],[19,1],[23,22],[29,5],[31,30],[37,18],[41,28],[43,8],[53,20],[71,19],[97,81],[59,25],[73,60],[67,33],[103,21],[61,13],[149,16],[89,49],[101,70],[107,4],[83,76],[79,10],[47,46],[191,103],[193,136]];
function prime(n){for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;}
if(bank.length!==27||new Set(bank.map(x=>x[0])).size!==27||
 bank.some(([p,r])=>!prime(p)||S.some(x=>x%p===r))||
 setup(1).U.some(x=>!bank.some(([p,r])=>x%p===r)))throw "bad bank";
```

The minimum specifies a congruence certificate. It neither produces consecutive primes unconditionally nor bounds the prime gap array's leading entry.
