# Rule 30–Nim independence is a one-pass effect for the width-eight menu

The [universal seven-row bank](https://github.com/eliottcassidy2000/math/commit/20ca1c8955cbce0dac98c03562dacb2e53591efe) separates the old read and the one-pass read. Time composition is different. At cyclic width eight, **no multiset of weights drawn from \(1,\ldots,16\) gives independence at any number of passes other than one**, and for some horizons even allowing all 255 nonzero weights cannot help. The same initial rows are iterated; there is no row refresh.

For two passes the joint Walsh mask \((87,21)\) survives all sixteen weights, and for three passes \((3,18)\) does. The universal seven-row bank at two passes has 3,414 nonconstant joint modes, including 29 with the old mask zero. So even the new marginal is not uniform at two passes with those seven rows. At width four the same seven weights give independence at horizons \(1,3,4,6\pmod8\) among positive horizons, showing that the width-eight obstruction is not a rule for all widths.

## Which failures are unavoidable even with arbitrary weights?

At width eight the entire map \(R^h\) on the 256 row states has preperiod 16 and period 40 beginning at \(h=16\). The following is an exact classification, not sampling of random boards:
* For \(h=6,13,14\), the normalized mask \((a,b)=(0,1)\) survives every nonzero weight. In fact the final scalar is nonuniform regardless of which nonempty weight multiset is used.
* At \(h=7,13,19,46,49\), the mask \((1,1)\) survives every nonzero weight. The last three horizons repeat modulo 40 once \(h\ge16\).
* At all other **positive** horizons the full bank of 255 nonzero weights gives a uniform joint pair. This is not an optimal-size claim. At \(h=0\), the reads coincide.

## Complete finite check

For any deterministic map of a row, the Walsh coefficient is the product over rows of the corresponding single-row coefficients. Repeating a weight preserves whether a coefficient is zero. This accounts for all multisets and includes both marginal axes. With \(b=0\), every \(a\ne0\) already vanishes at any nonzero weight. For the full multiplicative bank and \(b\ne0\), normalize \(b\) to 1: the transposed multiplication matrices act transitively and freely on nonzero masks (a nonzero functional cannot vanish on \((w-w')\) times every vector). Common scaling permutes the bank. Thus only the 256 candidate old masks need testing for the arbitrary-weight obstruction. The 16-weight restriction does not have that symmetry, so its test scans all masks.

The replay uses [Wolfram's Rule 30](https://reference.wolfram.com/language/ref/CellularAutomaton.html), the [bottom-field stabilization](https://github.com/eliottcassidy2000/math/commit/201153a7934027fb43f889055348a8c7739538ea) for the Nim basis, and the full row-state iteration. The [width-eight short doubling census](https://github.com/eliottcassidy2000/math/commit/09ac46ef98c377ed3ccc08aeb514955bad56f989) suggested checking a functional closure before generalizing across times. The [stable storage depth process](https://github.com/eliottcassidy2000/math/commit/aa7862af2e2b1ae6b5363a9117abc0c4a4e1fea7) suggested separating “same inputs at the next depth” from “fresh inputs with the same marginal”. No conditional or asymptotic statement about the single-seed Rule 30 sequence follows.

~~~js
function replay(n){
 const N=1<<n, B=[1,2,4,6,7,8,9], p=new Uint8Array(N);
 for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
 function mul(a,b,n){
  if(n===1)return a&b;
  let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,bd=mul(B,D,h);
  return (mul(A,C,h)^mul(1<<(h-1),bd,h))|((mul(A,D,h)^mul(B,C,h)^bd)<<h);
 }
 const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
  let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i,n)&a]<<i;return mask;
 }));
 const R=Array.from({length:N},(_,x)=>((x<<1|x>>(n-1))^(x|(x>>1|(x&1)<<(n-1))))&(N-1));
 let f=Array.from({length:N},(_,x)=>x),seen=new Map(),out=[];
 for(let h=0;;h++){
  const key=f.join(",");if(seen.has(key))return {start:seen.get(key),period:h-seen.get(key),out};
  seen.set(key,h);
  const ws=Array.from({length:N},(_,b)=>{
   const a=Int16Array.from(f,x=>p[x&b]?-1:1);
   for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){
    let u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;
   }
   return a;
  });
  const pass=(w,a,b)=>ws[T[w][b]][T[w][a]]!==0;
  let count=0,margin=0,menu=null,full=[];
  for(let b=1;b<N;b++)for(let a=0;a<N;a++){
   if(B.every(w=>pass(w,a,b))){count++;if(a===0)margin++;}
   if(n===8&&!menu&&T.slice(1,17).every((_,j)=>pass(j+1,a,b)))menu=[a,b];
  }
  if(n===8)for(let a=0;a<N;a++)if(T.slice(1).every((_,j)=>pass(j+1,a,1)))full.push(a);
  out.push({h,count,margin,menu,full});f=f.map(x=>R[x]);
 }
}
const four=replay(4),eight=replay(8);
const yes=(r,k)=>r.out.filter(k).map(x=>x.h).join(",");
if(four.start!==1||four.period!==8||yes(four,r=>r.count===0)!=="1,3,4,6")throw Error("four");
if(eight.start!==16||eight.period!==40||yes(eight,r=>r.menu===null)!=="1")throw Error("sixteen-menu");
if(yes(eight,r=>r.full.includes(0))!=="6,13,14"||yes(eight,r=>r.full.includes(1))!=="0,7,13,19,46,49"
 ||eight.out.some(r=>r.full.some(a=>a>1)))throw Error("arbitrary");
if(eight.out[2].count!==3414||eight.out[2].margin!==29||String(eight.out[2].menu)!=="87,21")throw Error("two-pass");
~~~
