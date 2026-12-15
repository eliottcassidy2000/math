# Four actual prime histories force a nonlinear cap-three apex

The [977/6977 cubic](https://github.com/eliottcassidy2000/math/blob/ad891bf8e7c3bf0e3cadebd7c0e7f53a0699090c/research/gilbreath_prime_wheel_linearizes_screened_cubic_carry.md) becomes affine on its prime realizations. That simplification does not extend to every signature. Here is a full cap-three square on consecutive primes, with the same ordinary parity, same half-gap depth-two centered seed screens, and same entire centered screen signature above them:

| Consecutive primes | Depth-two seed | Apex |
| --- | --- | --- |
| 15497,15511,15527,15541,15551,15559 | (0,1,1) | 1 |
| 2719,2729,2731,2741,2749,2753 | (0,3,1) | 1 |
| 389,397,401,409,419,421 | (0,1,3) | 1 |
| 10303,10313,10321,10331,10333,10337 | (0,3,3) | 3 |

The common masks by row are ({0},{1,3},{1,3}), then ({1,3},{0,2,4}), then {1,3}. In particular, the seed cap is certified, not clipped. For free high bits x and y, the apex is 1+2xy. All four states are actual. Every affine Boolean function has XOR zero on these four inputs, while the apex high bit has XOR one. Hence **two fixed XOR probes are necessary and sufficient**. Two are also needed in the adaptive worst case (one probe cannot vary its query). This is an interior effect, not a counterexample to Gilbreath. It strengthens the [two-realization, one-free-bit example](https://github.com/eliottcassidy2000/math/blob/f1b4ad8a011ce010b8016ccf5e886253ad409e3f/research/gilbreath-actual-prime-alias-with-zero-middle-and-pinned-ends.md).

A seven-prime square with apexes 0,2,0,0 instead has starts 195731,97847,67819,34721 and depth-two seeds (0,0,1,1), (0,0,3,1), (0,0,1,3), (0,0,3,3); its normalized apex is x(1−y). The replay finds a third square with eight primes (see the first nonlinear actual signature for raw length seven).

## Bounded-range census

For raw lengths 3 through 8, retain final masks {0,2}, {1,3}, or {0,2,4}, and require every centered depth-two mask to certify cap 3. The final masks imply raw range at most 5, so all raw lifts are obtained by testing normalized words in {0,…,5} with minimum zero. Group by **the entire** centered signature from depth two to the apex. At each stage, count signatures for which apex high-bit labels on the surviving states have no affine extension. Test all linear XOR masks relative to one state to eliminate the unknown affine constant.

| Raw length | All signatures | Independent screened seeds nonlinear | Raw lifts nonlinear | Wheel-admissible nonlinear | Actual nonlinear below 12 million |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 2 | 0 | 0 | 0 | 0 |
| 4 | 33 | 2 | 0 | 0 | 0 |
| 5 | 310 | 36 | 4 | 2 | 2 |
| 6 | 2,330 | 348 | 10 | 2 | 2 |
| 7 | 14,295 | 2,304 | 63 | 6 | 1 |
| 8 | 80,471 | 10,948 | 179 | 6 | 0 |

The first two nonlinearities at raw length four are eliminated by raw realizability alone, not by lack of prime examples. Thus the six-prime example is shortest **within this specified census**, not a claim at arbitrary ranges. Seed-only propagation is legitimate here because [unclipped centered masks are forward closed](https://github.com/eliottcassidy2000/each-problem/blob/2f45908680a73235a18654a7b510d3f9f4b7d74d/gilbreath/centered-masks-are-seed-only-all-heights.md); those same masks still constrain the reverse raw-lift problem.

Wheel admissibility tests each of 3,5,7 for an allowed common shift of the normalized half-gaps and a starting residue; at most nine labels are involved. CRT gives one shift and start satisfying all small wheels. Primes above the number of labels give no tuple obstruction; the physical offsets are even. Under Dickson, each surviving normalized word can be made consecutive by the [composite-hole CRT construction](https://github.com/eliottcassidy2000/math/blob/e7a6c114ec72b88e8ef8c21beca47aff4582dc61/research/gilbreath_zero_middle_unbounded_tags_one_bit_apex_union.md). This conditional interpretation is not needed for any of the actual-prime columns.

## Replay
```js
function setup(n){
const gcd=(a,b)=>b?gcd(b,a%b):a;
function screen(z,t,i){
 let lo=z[i],hi=lo,h=0,b=0;for(let j=0;j<=t;j++){const x=z[i+j];lo=Math.min(lo,x);hi=Math.max(hi,x);h=gcd(h,Math.abs(x-z[i]));if((j&t)===j)b^=x;}
 if(!h)return 1;let mask=0;for(let x=(b&(h&-h))?h:0;x<=hi-lo;x+=2*h){if(x>5)return -1;mask|=1<<x;}return mask;
}
function key(z){
 const t=z.length-1,f=screen(z,t,0);
 if(f!==5&&f!==10&&f!==21)return;
 const k=[];
 for(let a=2;a<=t;a++)for(let i=0;i<z.length-a;i++){const m=screen(z,a,i);if(m<0||a===2&&(m&~15))return;k.push(m);}
 return k.join(',');
}
function state(z){let bits=0,h;
 for(let a=1;z.length>1;a++){z=z.slice(1).map((x,j)=>Math.abs(x-z[j]));if(a===2){h=z;z.forEach((x,j)=>{bits|=(x>>1)<<j;});}}
 return [bits,z[0],h];
}
function wheel(z,p){
 for(let a=0;a<p;a++){let x=0,cover=1;for(const d of z){x=(x+2*(a+d))%p;cover|=1<<x;}if(cover!==(1<<p)-1)return true;}
 return false;
}
function add(m,z){const [b,y]=state(z);if(m.has(b)&&m.get(b)!==y)throw Error("ambiguous");m.set(b,y);}
function parity(b){let p=0;for(;b;b&=b-1)p^=1;return p;}
function affine(m){if(m.size<2||new Set(m.values()).size===1)return true;const [b,v]=[...m][0];
 for(let q=0;q<(1<<(n-2));q++)if([...m].every(([j,y])=>parity((b^j)&q)===(v!==y?1:0)))return true;
 return false;
}
const G=new Map(),z=[];
const fresh=()=>({raw:new Map(),wheel3:new Map(),wheel:new Map(),actual:new Map(),first:{},count:0,wr:{}});
function walk(j){
 if(j<n){for(let h=0;h<=5;h++){z[j]=h;walk(j+1);}return;}
 if(Math.min(...z)!==0)return;const k=key(z);if(!k)return;
 if(!G.has(k))G.set(k,fresh());const g=G.get(k);add(g.raw,z);g.count++;
 if(!wheel(z,3))return;add(g.wheel3,z);
 if(![5,7].every(p=>wheel(z,p)))return;add(g.wheel,z);g.wr[state(z)[0]]??=z.slice();
}walk(0);
return {G,key,state,add,affine};}
function census(N){
const S=new Uint8Array(N),p=[];for(let a=2;a*a<N;a++)if(!S[a])for(let b=a*a;b<N;b+=a)S[b]=1;
for(let a=5;a<N;a+=2)if(!S[a])p.push(a);
const z=p.slice(1).map((x,i)=>(x-p[i])/2),R=[];
for(const n of [3,4,5,6,7,8]){
 const {G,key,state,add,affine}=setup(n);
 for(let i=0;i+n<=z.length;i++){const w=z.slice(i,i+n);if(Math.max(...w)-Math.min(...w)>5)continue;const k=key(w);if(!k)continue;const g=G.get(k);
  if(!g)throw Error("missing signature");const [b,y,h]=state(w);if(g.wheel.get(b)!==y)throw Error("bad wheel");add(g.actual,w);g.first[b]??={p:p.slice(i,i+n+1),w,h,y};}
 const stats={n,all:G.size},samples={};
 for(const [k,g] of G){g.seed=new Map();const A=k.split(",").slice(0,n-2).map(Number);
  function f(v){if(v.length<A.length){for(let h=0;h<4;h++)if(A[v.length]&(1<<h))f([...v,h]);return;}
   let b=0;v.forEach((x,j)=>{b|=(x>>1)<<j;});while(v.length>1)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));g.seed.set(b,v[0]);
  }f([]);
 }
 for(const what of ["seed","raw","wheel3","wheel","actual"]){
  stats[what]={nonempty:0,varied:0,nonlinearBinary:0,threeOut:0};
  for(const [k,g] of G){const m=g[what];if(!m.size)continue;stats[what].nonempty++;const q=new Set(m.values()).size;if(q>1)stats[what].varied++;
   if(q===2&&!affine(m)){stats[what].nonlinearBinary++;samples[what]??={k,data:[...m],wr:g.wr,first:g.first};}if(q>2)stats[what].threeOut++;
  }
 }
 R.push({stats,samples});
}
return R;}
console.log(JSON.stringify(census(12000000),null,2));
```
