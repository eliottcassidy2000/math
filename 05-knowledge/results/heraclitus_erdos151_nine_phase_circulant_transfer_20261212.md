# Nine phases repair the next family of K4-free 8-regular circulants

[Ramanujan](https://github.com/eliottcassidy2000/math/commit/677d29e289b73639770a1308c2368adf66e9448e) covers orders not divisible by 9. On order n=9m, with gcd(m,210)=1, every K4-free circulant with four opposite non-involutory step pairs has a two-color edge palette avoiding monochromatic triangles, using the step and start modulo 9. The assertion also holds when m=2,4,5,7 and at n=99. This adds an infinite family of orders divisible by 9 to the Erdős #151 coloring approach. It does not prove the general conjecture.

## Why order 261 covers the infinite family

By [Riemann's criterion](https://github.com/eliottcassidy2000/math/commit/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28), only two cases need checking: one pair has order three, or three pairs are the generator pairs of the subgroup of order nine. Work with CRT coordinates Z/9 x Z/m. The order-three pair in the first case has second coordinate zero, leaving at most three arbitrary second coordinates. The three pairs in the second case have second coordinate zero, leaving only one. Keep the first coordinates of all four oriented steps.

Apply the [short-relation transfer](https://github.com/eliottcassidy2000/math/commit/b2ff16f04c68ef477c61f78de1bb29d03b937528) to the second coordinates, padding to three variables if needed. In the padded case the rows requiring an unused variable to be zero already occur among the short forms and thus stay zero. Since all relevant minor primes divide 210, the exact pattern of vanishing forms with norm at most three is reproduced in Z/29. The transfer proof is unaffected by using Z/9 in the first coordinate. It preserves step types and all link edges, excludes involutions and repeated pairs, and transports all triangle clauses with start phases modulo 9. It also preserves the marked subgroup condition: the special steps with second coordinate zero and order three or nine retain those orders. Changing a step representative from s to -s only permutes its nine color positions by a shift.

The representative is now a K4-free circulant of order 261. The finite certificate below handles every exceptional set there, then pulls back *the palette table* (not a graph homomorphism). The red-edge reduction is exactly Riemann's.

## Certificate and sharp failure of a too-short phase

At 261 there are 349,630 exceptional step sets. The K4 test leaves 348,957, representing 5,932 distinct keyed mod-nine color instances; all admit a palette. The search also certifies order 18, 36, 45, 63, 72 and 99 directly. This includes n=9p for every prime p except 3; order 9 itself has no K4-free candidate with four step pairs.

At n=27 the set {1,2,4,9} is K4-free, and mod 9 already fails on the order-three triangle: all three edges start in the same residue and have the same step. Mod 27 repairs all 180 exceptional K4-free sets at order 27. This does not establish that 27 phases suffice for every order with exactly three factors of 3; that would require a larger representative test or more reductions.

## Replay

The test enumerates the union of the exceptional cases without counting their intersection twice, by first requiring the order-three pair, then requiring the three order-nine generator pairs but excluding the order-three pair. The triangle search is on one cyclic link; adding an edge with an existing common neighbor detects an induced or non-induced K4 at 0. Each three-phase or nine-phase clause is specified by signed neighbor labels and the start residue. For each board the key caches the complete clause data, not a degree signature. The solver uses ordinary not-all-equal unit propagation plus exhaustive branching. No random pruning occurs.

```js
function nine(n,m){
const S=Array.from({length:(n-1)>>1},(_,i)=>i+1),h=n/3,t=n/9,G=[t,2*t,4*t],cache=new Map;
let total=0, kfree=0, fail=[];
function test(s){total++;const D=new Int16Array(n).fill(-1),V=s.flatMap((v,i)=>{D[v]=2*i;D[n-v]=2*i+1;return [v,n-v]});
 const E=new Uint8Array(8),T=[];
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
  const d=D[(V[j]-V[i]+n)%n];if(d<0)continue;
  if(E[i]&E[j])return;E[i]|=1<<j;E[j]|=1<<i;T.push([i,j,d]);}
 kfree++;
 const key=V.filter((_,i)=>!(i%2)).map(x=>x%m).join()+":"+T.map(x=>x.join("")).join();
 if(!cache.has(key)){
  const clauses=new Map;
  for(let p=0;p<m;p++)for(const [i,j,k] of T){
   const u=p+V[i],v=p+V[j];
   const a=[m*(i>>1)+(i%2?u:p)%m,m*(j>>1)+(j%2?v:p)%m,m*(k>>1)+(k%2?v:u)%m];
   const b=[...new Set(a)].sort((x,y)=>x-y);clauses.set(b.join(),b);
  }
  const C=[...clauses.values()];
  function dfs(y){
   for(let dirty=true;dirty;){dirty=false;
    for(const c of C){let t=0,j=-1;for(const v of c)if(y[v]<0){t++;j=v;}
     let M=0;for(const v of c)if(y[v]>=0)M|=1<<y[v];
     if(M===3)continue;
     if(!t)return false;
     if(t===1&&M){y[j]=M===1?1:0;dirty=true;}
    }
   }
   let j=-1,min=4;
   for(const c of C){let M=0,k=0,l=-1;for(const v of c){if(y[v]<0){k++;l=v;}else M|=1<<y[v];}
    if(M!==3&&k<min){j=l;min=k;}}
   if(j<0)return true;
   const z=y.slice();z[j]=0;y[j]=1;return dfs(z)||dfs(y);
  }
  const y=new Int8Array(4*m).fill(-1);y[0]=0;cache.set(key,dfs(y));
 }
 if(!cache.get(key)&&fail.length<10)fail.push(s);
}
const U=S.filter(x=>x!==h);
for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=j+1;k<U.length;k++)test([U[i],U[j],U[k],h].sort((a,b)=>a-b));
if(t===Math.trunc(t))for(const x of U)if(!G.includes(x))test([...G,x].sort((a,b)=>a-b));
return {n,m,total,kfree,types:cache.size,fail};
}
for(const n of [18,36,45,63,72,99,261]){
 const x=nine(n,9);if(x.fail.length)throw Error(JSON.stringify(x));console.log(x);
}
const a=nine(27,9),b=nine(27,27);
if(!a.fail.some(s=>s.join()==="1,2,4,9")||b.fail.length||b.kfree!==180)throw Error("order 27");
console.log(a,b);
```
