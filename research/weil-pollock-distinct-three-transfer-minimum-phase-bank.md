# Minimum product for a distinct three-transfer phase bank through 27¼

In the **fixed bank, every input phase** model, the least product of three split primes (repetition allowed) guaranteeing four distinct positive shifted terms for Q/a² in [27,109/4] is **53,641=7·79·97**. The upper bound, including indices at least 2, is [Shannon's three-transfer certificate](https://github.com/eliottcassidy2000/math/blob/120f3ec9bb6dcf4038d4c08f7b8db54ef1d68a9e/research/shannon-pollock-three-transfers-distinct-upper-band.md).

A bank is the array of eight subset choices of three named transfers, followed by unit rotation or sign folding. This minimum does **not** rule out a smaller divisibility criterion using other representations, additional factors, or a bank chosen depending on the norm. All lower-bound witnesses apply to the fixed set of eight moves.

## Positivity gate

At the endpoint Q/a²=109/4 the positive range for t=tan(distance from vertical)/√3 is 1/18<t<2/√315. Enlarge it to rational endpoints 55555/10⁶ and 112688/10⁶. Of the 353 three-prime multisets of product at most 53641, only seven can cover the phase circle even with those relaxed endpoints. Sort the translated starts of the two arcs and compare successive gaps to their common length using integer slope comparisons. A strict gap in these enlarged intervals is already a failure for the requested interval. One can realize a rational direction in the open gap: start from (x/a,y/a)=(1/2,3) and use the dense rational rotations of the conic. Clear denominators and scale the center by the bank product to install available transfer factors. No such scaling changes the phase or relative norm.

## Distinctness gate

The six smaller survivors each fail on a rational collision ray. At u=481107/500000 use the point (x/a,y/a)=(u,2+u), where a+x=3a−y and the ratio 4u²+12u+12 lies in the requested band. Rotate the input backwards by the bank choice indicated below. The anchor reaches the collision, while exact rational checks of all other choices and six units reject a distinct positive quartet. Anchor indices start at zero (empty choice) and each new prime appends a translated copy of the preceding array.

| Product | Transfer primes | Failed anchor |
|---:|:---|---:|
| 11557 | 7,13,127 | 2 |
| 20461 | 7,37,79 | 1 |
| 20839 | 7,13,229 | 2 |
| 33733 | 7,61,79 | 1 |
| 39403 | 7,13,433 | 4 |
| 41587 | 7,13,457 | 2 |
| 53641 | 7,79,97 | no failure needed |

Clearing denominators gives lattice inputs, and a further integer scale supplies both conjugates of each required prime. The negative result is about the specified transfer cube, not other orientations the scaled norm might have.

The [positivity-only 7·13·127 cover](https://github.com/eliottcassidy2000/math/blob/b6b2ef186909b744cc3e355f01102dda1488464b/research/hardy-pollock-four-transfer-cover-beyond-27.md) supplies the smaller comparison bank. The [mixed-91 endpoint test](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md) motivates a separate angular wall test. The [integer corner fence](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md) explains why a positive hit and distinct near indices are different readouts.

```js

const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c], norm=([a,b])=>a*a+3n*b*b;
const conj=([a,b])=>[a,-b], rot=([a,b])=>[a-3n*b,a+b];
const sector=z=>{for(let i=0;i<6;i++){if(z[0]>0n&&z[1]>=0n&&z[1]<z[0])return z;z=rot(z);}throw Error("sector");};
const cmp=([a,b],[c,d])=>b*c<a*d?-1:b*c>a*d?1:0;
const P=Array.from({length:1100},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p%3===1});
function raw(p){for(let y=1;3*y*y<4*p;y++){const x=Math.sqrt(4*p-3*y*y);if(Number.isInteger(x)&&x%2===y%2)return [BigInt(x),BigInt(y)];}throw Error(p);}
function variants(W){let A=[{z:[1n,0n],D:1n}];for(const p of W){const g=raw(p),V=mul(g,g),m=norm(g);A.push(...A.map(({z,D})=>({z:mul(z,V),D:D*m})));}return A;}
function cover(W,Lo,Hi){
 const D=mul(Hi,conj(Lo)),S=variants(W).flatMap(({z})=>[sector(mul(z,Lo)),sector(mul(z,conj(Hi)))]);
 S.sort(cmp);S.push(rot(S[0]));
 let sign=0;
 for(let i=0;i<S.length-1;i++){
  const [a,b]=S[i], [c,d]=S[i+1],cross=a*d-b*c,dot=a*c+3n*b*d;
  if(dot<=0n||D[0]*cross>D[1]*dot)return -1;
  if(D[0]*cross===D[1]*dot)sign=1;
 }return sign===1?0:1;
}
const L=[1000000n,55555n],H=[1000000n,112688n];
if(18n*L[1]>=L[0]||315n*H[1]**2n<=4n*H[0]**2n)throw Error("not enlarged");
const U=962214n,T=1000000n,V=2n*T+U, q=4n*U*U+12n*U*T+12n*T*T;
if(q<27n*T*T||4n*q>109n*T*T)throw Error("collision norm");
function obstruction(W){
 const A=variants(W);
 for(let i=0;i<A.length;i++){
  const {z:s,D:sd}=A[i];let possible=false;
  for(let j=0;j<A.length;j++){if(j===i)continue;
   const {z:t,D:td}=A[j];let z=mul(mul(t,conj(s)),[U,V]), d=sd*td*T;
   for(let k=0;k<6;k++){
    const [x,y]=z;
    if(x>-d&&x<d&&y>-3n*d&&y<3n*d&&(x*y)!==0n&&
     ![2n*d+(x<0n?-x:x),2n*d-(x<0n?-x:x)].includes(y<0n?-y:y))possible=true;
    z=rot(z);d*=2n;
   }
  }
  if(!possible)return i;
 }return -1;
}
let count=0,keep=[];
for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)for(let k=j;k<P.length;k++){
 const W=[P[i],P[j],P[k]],p=W[0]*W[1]*W[2];if(p>53641)break;
 count++;if(cover(W,L,H)>=0)keep.push([p,W,obstruction(W)]);
}
keep.sort((a,b)=>a[0]-b[0]);const expected=[[11557,[7,13,127],2],[20461,[7,37,79],1],[20839,[7,13,229],2],[33733,[7,61,79],1],[39403,[7,13,433],4],[41587,[7,13,457],2],[53641,[7,79,97],-1]];
if(count!==353||JSON.stringify(keep)!==JSON.stringify(expected))throw Error("banks");

```
