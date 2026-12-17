# Several aligned Pascal blocks give a permanent 39,821-unit prime-2 parity budget

On every right edge after the actual prime prefix through **1,742,539**, there must be at least **39,821 odd half-gap drivers**, including at least **18,124 at depths 65,536 and later** and **7,924 at depths 98,304 and later**. Arbitrary positive half-gaps may follow the anchored prefix. This improves the total budget of 32,253 from [Littlewood's one-block weight anchor](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) without adding a prime to that anchor. The next-gap ceiling is at least 39,822. Any driver at depth below 98,304 and height at most 7,925 cannot dominate its later suffix. These are uniform lower bounds, not an unrestricted upper bound on the actual next gap or the height of a driver.

## Count how many odd coefficients a lane requires, not just whether it is occupied

Write the reversed half-gap parity word at an arbitrary later endpoint as b and its Pascal transform as c. The latter gives the edge parities. Take P a power of two, and use J consecutive aligned P-blocks of b that are wholly inside the old anchored prefix. Their high addresses are q+i for 0≤i<J. For each low address u, take the low-digit Pascal transform separately in each of the J blocks. At u the resulting J-bit vector is
```
Y[u]_i = XOR_v ( [ v subset-of (q+i) ] * c[vP+u] ).
```
This follows by applying the inverse Pascal transform b_j = XOR_(k subset-of j) c_k and cancelling the low subset transform twice. Every odd c contributes a column in exactly one lane u.

Fix Q a power of two with J≤Q. Put h=q mod Q. At low high-address digit r=v mod Q, the column through the J rows is the mask whose i-th bit is one when r is a submask of (h+i) mod Q, further multiplied by the upper-digit condition. There is at most one boundary crossing of Q among the J rows. On each side of the boundary that upper-digit condition is constant. Hence the possible column is either the full low-pattern mask, its restriction to the left or right side, or zero. Allow all of these, regardless of whether their upper-digit conditions can occur together. This relaxation only lowers the minimum number of odd coefficients. If counting at depth kP and later for 0≤k≤Q, allow columns v<k at zero cost: these consist exactly of the full masks for r=0,...,k−1 because their upper digits are zero. Charge one for every other nonzero column. Repeated identical column types can be cancelled in pairs in this relaxed problem, so a small XOR subset DP gives the minimum price for each of the 2^J observations. Summing the prices over u gives a bound on the odd drivers at the requested depth; there is no double counting.

For all future endpoints we need only check the P possible offsets of the first wholly aligned block within the reversed anchor, and the Q possible values of h. The two relaxations may produce a lower bound that is not attained by any actual edge. The replay minimizes over all these offset/phase pairs, using a sliding Pascal update independently checked at sampled offsets.

## Results on the unchanged prime anchor

The seven-block result uses P=16,384 and Q=8. The independent three-block decomposition (P=32,768, Q=4) gives lower bounds 36,447 at depth zero, 24,241 at depth 32,768, and 16,007 at depth 65,536. Keeping more high-digit observations improves all three simultaneously here.

| Inclusive depth | Guaranteed odd drivers from seven blocks |
|---:|---:|
| 0 | 39,821 |
| 16,384 | 34,447 |
| 32,768 | 29,353 |
| 49,152 | 24,251 |
| 65,536 | 18,124 |
| 81,920 | 12,081 |
| 98,304 | 7,924 |

The connection with [Fermat's finite-extension suffix minimization](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md) is integer weight minimization on a binary affine solution set. Here the observations sit on the permanent prime anchor, not a strip of a fixed number of appends. The [sliding rank anchor](https://github.com/eliottcassidy2000/math/blob/015e2d2d4bd8c867d9b690fabcc852d1818290d1/research/gilbreath-prime2-sliding-pascal-rank-anchor.md) likewise keeps one physical alignment at a time, but measures rank rather than the integer number of contributors each low lane needs.

## Exact JavaScript replay

```js
function multi(P,J,Q,anchor=65536,limit=2000000,force=false){
 const sieve=new Uint8Array(limit+1),p=[];
 for(let t=2;t*t<=limit;t++)if(!sieve[t])for(let i=t*t;i<=limit;i+=t)sieve[i]=1;
 for(let t=3;t<=limit&&p.length<2*anchor;t+=2)if(!sieve[t])p.push(t);
 if(p.length!==2*anchor)throw Error("raise sieve");
 const g=p.slice(1).map((x,i)=>((x-p[i])/2)&1).reverse();
 const nstates=1<<J;
 if(J*P+P-1>g.length)throw Error("anchor too short");
 const C=[];
 for(let h=0;h<Q;h++){
   const left=(1<<Math.min(J,Q-h))-1,right=(nstates-1)^left;
   const pats=Array.from({length:Q},(_,v)=>{
     let x=0;for(let i=0;i<J;i++)if((((h+i)%Q)&v)===v)x|=1<<i;return x;
   });
   const D=Array.from({length:Q+1},(_,skip)=>{
     const d=new Uint8Array(nstates).fill(100);d[0]=0;
     const opts=[...new Set([...pats,...pats.map(u=>u&left),...pats.map(u=>u&right)])];
     for(const u of opts){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],1+e[i^u]);}
     for(const u of pats.slice(0,skip)){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],e[i^u]);}
     return d;
   });C.push(D);
 }
 const A=new Uint8Array(P);
 function st(s){const b=new Uint8Array(P);for(let j=0;j<J;j++)for(let i=0;i<P;i++)b[i]|=g[s+j*P+i]<<j;
   for(let k=1;k<P;k*=2)for(let i=0;i<P;i++)if(i&k)b[i]^=b[i-k];return b;}
 A.set(st(0));
 const z=Array.from({length:Q+1},()=>[Infinity,0,0]), H=new Uint32Array(nstates), W=new Uint32Array(A.buffer);
 for(let s=0;s<P;s++){
   H.fill(0);for(let i=0;i<P;i++)H[A[i]]++;
   if(s%1009===0||s===P-1||force){const b=st(s);if(b.some((v,i)=>v!==A[i]))throw Error("bad slide "+s);}
   for(let h=0;h<Q;h++)for(let k=0;k<=Q;k++){
     const d=C[h][k];let v=0;for(let i=1;i<nstates;i++)v+=d[i]*H[i];
     if(v<z[k][0])z[k]=[v,s,h];
   }
   if(s===P-1)break;
   let hi=A[P-1];for(let j=0;j<J;j++)hi^=(g[s+j*P]^g[s+(j+1)*P])<<j;
   for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>8)|(W[i+1]<<24);
   const i=W.length-1;W[i]=((W[i]^(W[i]>>>8))&0x00ffffff)|(hi<<24);
 }
 return {P,J,Q,prime:p.at(-1),z};
}
for (const [P,J,Q,expected] of [
 [32768,3,4,[36447,24241,16007,0,0]],
 [16384,7,8,[39821,34447,29353,24251,18124,12081,7924,0,0]]
]) {
 const r=multi(P,J,Q);
 if (r.prime!==1742539 || r.z.map(a=>a[0]).join()!==expected.join()) throw Error(JSON.stringify(r));
}
```
