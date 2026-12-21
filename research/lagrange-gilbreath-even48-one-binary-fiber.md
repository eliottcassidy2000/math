# The 2,049 width-48 optima are one binary cube and one isolated table

**FINITE-EXACT.** In [Hardy's census](https://github.com/eliottcassidy2000/math/blob/6c2fd2caa81ff402dcb85aac646867164dbcf0fc/research/hardy-gilbreath-symmetric-height-two-even-degree-census-through48.md), symmetric tables have binary heights at proper weights, height 2 at weight 48, and minimum degree 47. The 2,049 optima have just two reflected pair-sum signatures. Write (e_j=h(j)+h(48-j)), (1\le j\le23).

- The canonical optimum has h(0)=0, h(24)=1 and all e_j=2. It has 47 proper height-one layers.
- Every other optimum has h(0)=h(24)=0 and pair sums `22102111001121101011000`. It has **19** proper height-one layers. The eleven pairs with sum one can be oriented independently, giving a literal eleven-bit cube.

The proper-support generating polynomial is therefore **x^47 + 2048 x^19**. This is the even-width counterpart to [the signed reflected fibers at 35](https://github.com/eliottcassidy2000/abstract-structures/blob/60ac5d086b81f6ec750bbb05534ad0f71baa0dcc/abstract-concepts/gilbreath-order-35-reflected-pascal-support-fibers.md); the top Pascal coefficients of reflected weights now agree rather than cancel. No prime realization is claimed.

## The next coefficient reads every orientation

Let c be the 47th Newton coefficient. Swapping the active weight in a sum-one pair changes c by (\pm\binom{48}{j}), by Pascal addition applied to the two opposite signed row-47 entries. The next coefficient is therefore an affine subset sum of eleven named weighted row-48 entries. All 2,048 values are distinct. The least separation between two values is 15,134, and the least absolute value is 97,451,137,102; the isolated canonical table instead has c=1. This quantifies how far the noncanonical cube sits from a second cancellation.

More generally, at even width k, if the top coefficient vanishes, interior reflection fixing weights 0 and k sends (c\) to (2-h(0)-c\) when the terminal height is 2. Indeed, the two row-(k−1) sums add to the negative of the interior row-k sum, minus (2h(0)). Thus in the width-48 cube the values reflect around 1, and 1,024 are positive and 1,024 negative.

## Replay

The pair-sum signature search is adapted from Hardy's complete top-equation replay. Orientations are then evaluated directly in row 47. No floating point is used for binomial coefficients.

```js
const expected=[1,1,1,3,1,1,7,1,1,3,1,25,3,1,1,3,65,1,19,1,1,67,1,2049];
const R=[];for(let k=48;k<=48;k+=2){
 let A=[1n],B=[1n];for(let j=1;j<=k;j++)A.push(A[j-1]*BigInt(k-j+1)/BigInt(j));
 for(let j=1;j<k;j++)B.push(B[j-1]*BigInt(k-j)/BigInt(j));
 const m=k/2,n=(m-1)>>1,L=new Map(),sg=i=>i%2?-1n:1n;
 const C=Array.from({length:m-1},(_,i)=>sg(i+1)*A[i+1]);let cnt=0,pal=0,low=0,fibers=[];
 function go(i,j,s,x,w,cb){
  if(i===j){cb(s,x,w);return;}
  for(let e=0;e<=2;e++)go(i+1,j,s+BigInt(e)*C[i],x+e*3**i,w*(e===1?2:1),cb);
 }
 go(0,n,0n,0,1,(s,x,w)=>{let a=L.get(s);if(!a)L.set(s,a=[]);a.push([x,w]);});
 function expand(i,x,d){
  if(i===m-1){if(d===0n)low++;return;}
  const j=i+1,q=k-j,e=Math.floor(x/3**i)%3;
  for(let a=0;a<=1;a++){
   const b=e-a;if(b<0||b>1)continue;
   expand(i+1,x,d-sg(j)*(BigInt(a)*B[j]+BigInt(b)*B[q]));
  }
 }
 go(n,m-1,0n,0,1,(s,x,w)=>{
  for(let a=0;a<=1;a++)for(let h=0;h<=1;h++){
   const list=L.get(-2n-BigInt(a)-sg(m)*BigInt(h)*A[m]-s);
   if(list)for(let [y,v] of list){
    cnt+=w*v;if(w*v===1)pal++;let e=Array.from({length:m-1},(_,i)=>Math.floor((x+y)/3**i)%3);fibers.push({a,h,e:e.join(''),support:a+h+e.reduce((u,v)=>u+v,0),size:w*v});
    expand(0,x+y,-BigInt(a)-sg(m)*BigInt(h)*B[m]);
   }
  }
 });
 R.push({k,fibers});
 if(cnt!==expected[k/2-1]||pal!==1||low!==0)throw Error([k,cnt,pal,low]);
}

const F=R[0].fibers.sort((a,b)=>a.size-b.size);
if(F.length!==2||F[0].support!==47||F[1].support!==19||F[1].size!==2048||F[1].e!=="22102111001121101011000")throw Error("fiber");
const B=[1n];for(let j=1;j<48;j++)B.push(B[j-1]*BigInt(48-j)/BigInt(j));
let D=[0n];for(let j=1;j<=23;j++){
 const q=48-j,e=+F[1].e[j-1],sg=x=>((47-x)&1)?-1n:1n;
 D=D.flatMap(x=>[0,1].filter(a=>e-a>=0&&e-a<=1).map(a=>x+BigInt(a)*sg(j)*B[j]+BigInt(e-a)*sg(q)*B[q]));
}
D.sort((a,b)=>a>b?1:a<b?-1:0);
const min=(a,b)=>a<b?a:b;
if(new Set(D).size!==2048||D.slice(1).map((b,i)=>b-D[i]).reduce(min)!==15134n||
 D.map(x=>x<0n?-x:x).reduce(min)!==97451137102n||D[0]+D.at(-1)!==2n||
 D.filter(x=>x>0n).length!==1024)throw Error("next coefficient");
```
