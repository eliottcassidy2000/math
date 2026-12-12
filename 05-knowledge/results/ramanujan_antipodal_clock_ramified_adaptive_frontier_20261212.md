# The adaptive clock advantage survives every dyadic replication

[Euler's 16-site precision frontier](euler_antipodal_clock_all_banks_and_adaptive_precision_20261212.md) can be lifted as a whole, not just by replicating a single blind pair. For every dyadic b>=1, consider the 2,048 signed rotation classes obtained by repeating each letter of a 16-site half-word b times. On **this embedded family**, at half-length 16b, the exact adaptive Pareto frontier (total prefix digits, maximum prefix depth) is

    (25b+1, 25b+1),  (32b+2, 22b+1),  (36b+2, 20b+1).

The exact fixed-bank frontier consists of the two endpoints. In particular the middle adaptive budget saves 4b digits over every fixed bank subject to the same cap. Each lower bound also applies to the unrestricted 16b-site family, but the upper banks here decode only the repeated-letter subfamily.

## The ramified prefix tree

Write eta for a primitive (32b)-th root and zeta=eta^b. If A=(1-zeta) P(zeta)/2, normalizing the replicated word gives the *same* A in the larger ring: its polynomial is (1+eta+...+eta^(b-1)) P(eta^b). Thus all odd packets are embeddings of A^e sigma_(-e)(A). The classes stay distinct: on the full signed periodic word every change of sign is on the site-b lattice, and there is at least one change, so a rotation of a replicated word into another must move by a multiple of b.

For the uniformizers pi=1-zeta and Pi=1-eta, the extension multiplies valuations by b. In fact the leading term of 1-(1-Pi)^b is a unit times Pi^b; all intervening binomial coefficients are even and v_Pi(2)=16b. The base ring has v_pi(2)=16. Consequently two packet outputs first differing at base depth d first differ at big depth

    L_b(d)=b(d-1)+1.

This is equality of prefix partitions; one does not have to assume that a big packet is a string of literally repeated digits. There are only sixteen relevant e modulo 32 up through depth 32b: A is a unit (its signed transition count is odd), and repeated squaring gives A^32=1 mod pi^32. Indeed squaring an element congruent to 1 at valuation v raises this lower bound to min(2v,16+v). Within the tested depth range duplicate exponent streams supply exactly the same partitions, and need never both be read.

For a path using r informative streams with final base depths d_j, the scaled cost is therefore

    b W + r,  where W=sum_j(d_j-1).

Only the next distinguishing bit need be queried: all earlier digits in that packet are constant on the surviving classes and cost nothing until that packet is actually extended. This preserves completeness even for policies that choose the next packet from earlier answers.

## Exact frontier and finite certificate

The high and low endpoints are attained by reading exponent 3 to base depth 26, or exponents 1 and 3 to depths 17 and 21. No cap below 20b+1 works because of the 48/60 pair. Below 25b+1, no fixed bank has one stream that splits all three of Euler's test pairs; any bank needs a stream at depth at least 20b+1 and a second at depth at least 16b+1. This proves the fixed frontier.

Euler's adaptive cap-23, budget-34 decoder lifts: each path with at least two streams has W<=32 and W+r<=34, hence bW+r<=32b+2. A path with one stream has depth at most 22b+1. The matching necessary bounds reduce to exactly three finite *failed* games, at the indicated base caps:

    cap 26, budget 25b
    cap 25, budget 32b+1
    cap 22, budget 36b+1.

Test each at the single weight b=16. Why does that cover all b? In a failed game the intercept is 0 or 1, so an affordable nonempty path must have W<=the stated slope. At equality affordability depends only on r and the intercept. At strictly smaller W, every path (r<=16) is affordable at b=16. Thus any successful policy at any b would also succeed at b=16. Caps larger than 26 do not affect the first test: opening any informative prefix past base depth 26 alone exceeds 25b. The three failures give the respective total-budget lower bounds, and the cap-20 collision gives the absolute depth floor.

This is a precision dictionary, not a theorem that arbitrary long clocks decompose into repeated letters. The narrow point is the one-digit intercept per active packet rather than pure b-fold digit scaling. It lets one transfer a complete finite adaptive optimization through the ramified embedding.

## Replay

No lookup files needed. The tests use all 2,048 classes and all sixteen exponent streams. At any node, each query that truly distinguishes two classes costs at least b, so the binary leaf-count pruning is exact. A memoized failure at a given remaining budget also certifies every smaller budget for that state.

```js
const packetWords=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const V=Array.from({length:16},(_,i)=>packetWords(16,2*i+1).map(w=>parseInt(w.split("").reverse().join(""),2)));
function solve(cap,slope,intercept,b){
 const costs=d=> d===0?0:b*(d-1)+1, D=new Uint8Array(16);
 const memo=new Map();let visited=0;
 function go(S,budget){
  if(S.length===1)return true;
  if(budget<Math.ceil(Math.log2(S.length))*b)return false;
  let opts=[];
  for(let j=0;j<16;j++){
   let z=0;const v=V[j][S[0]];
   for(const x of S)z|=v^V[j][x];
   if(!z)continue;
   const q=32-Math.clz32(z&-z);
   if(q>cap)continue;
   const p=costs(q)-costs(D[j]);if(p>budget)continue;
   const L=[],R=[];for(const x of S)((V[j][x]>>>(q-1)&1)?R:L).push(x);
   opts.push([j,p,q,L,R]);
  }
  if(!opts.length)return false;
  const key=S.join(",")+"|"+D.join(",");if((memo.get(key)??-1)>=budget)return false;
  visited++;
  opts.sort((a,b)=>(Math.max(a[3].length,a[4].length)*(a[1]+1))-(Math.max(b[3].length,b[4].length)*(b[1]+1)));
  for(const [j,p,q,L,R] of opts){
   const d=D[j];D[j]=q;
   const [A,B]=L.length>=R.length?[L,R]:[R,L];
   const win=go(A,budget-p)&&go(B,budget-p);D[j]=d;
   if(win)return true;
  }
  memo.set(key,budget);return false;
 }
 return {cap,slope,intercept,b,win:go(V[0].map((_,i)=>i),slope*b+intercept),visited};
}

for(const args of [[26,25,0,16],[25,32,1,16],[22,36,1,16]]) {
 const result=solve(...args);
 if(result.win)throw Error("unexpected feasible policy");
 console.log(result);
}
const middle=solve(23,32,2,16);
if(!middle.win)throw Error("missing middle policy");
console.log(middle);
```

Observed nontrivial state counts in the three failing games: 18,052; 100,819; 155,129. The middle test succeeds after 3,716 states.
