# Degree six suffices for the same eight three-wrap centers

The particular centers in the [degree-seven lift](https://github.com/eliottcassidy2000/math/blob/f756faf4b2610b850aa44eb68c4a55b08b5fde25/research/collatz-three-wrap-degree-seven-interpolated-centers.md) admit degree-six interpolation with the **same integral merger root progressions on both rails**. The same cells by center and wrap, with new factors, are below product cap 4M. A common square of radius **O(M^(5/6))** works along infinite sequences. No centers, merger offsets, or fault promises change. This is not an optimality claim or a descent theorem.

The plus sites are 0,1,2,3,5,6,7,8. The minus sites are 0,1,2,3,4,5,6,8. The replay gives the orderings of the eight ordinates and the explicit rational polynomials in low-to-high coefficient order. A barycentric search found assignments for which the degree-seven coefficient cancels. The proof does not depend on the search: the replay checks the eight exact evaluations. Both leading coefficients are positive, which matters now that the degree is even.

To check M(t_0+h k)≡r mod L on the whole integral progression, expand the numerator in k and check that it minus r times its denominator has all coefficients divisible by L times the denominator. The replay uses the same L=371712 and r=223017 or 148683 as in the degree-seven construction. This certifies more than observing isolated roots.

A product in center C has the rational polynomial factor t−e_C. Clearing the quotient coefficients using the order's denominator b_i times the interpolation denominator D shows that |t−e_C|/gcd(|t−e_C|,b_i D) is an integer factor of size Θ(|t|), whose cofactor is O(|t|^5). With M=Θ(t^6), both fit in the claimed square. The [eight-center cover](https://github.com/eliottcassidy2000/math/blob/d9cfa90678687c4d1dc3b652352ac17786b641b2/research/ramanujan_collatz_three_wrap_eight_shared_centers.md) gives at least three distinct parity-separating products per scale. This is checked again below together with actual factorizations. The broad diagonal cross-scale reads keep their square-root size and their one-error guarantee.

```js
const data=[{"rail":0,"n":[0,1,2,3,5,6,7,8],"ord":[3,2,7,6,1,4,5,0],"p":["-29003520","-15982736","24387462","-10232915","1822095","-146069","4323"],"d":"3144960","t0":"22169784000","step":"106274488320"},{"rail":1,"n":[0,1,2,3,4,5,6,8],"ord":[2,3,6,7,4,5,1,0],"p":["-4294080","-6413352","10216580","-4731650","934725","-82918","2695"],"d":"1572480","t0":"4216849560","step":"53137244160"}];
const centers=[[["8","1"],["190","21"],["241","26"],["83","9"],["343","36"],["139","16"],["153","26"],["731","112"]],[["4","1"],["62","21"],["71","26"],["25","9"],["89","36"],["53","16"],["27","26"],["129","112"]]].map(a=>a.map(b=>b.map(BigInt)));
const T=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]].map(a=>a.map(BigInt));
const evalP=(p,x)=>p.reduceRight((a,z)=>a*x+z,0n);
const abs=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):abs(a);
const choose=(n,k)=>{let q=1n;for(let i=1;i<=k;i++)q=q*BigInt(n-i+1)/BigInt(i);return q};
for(const {rail,n,ord,p,d,t0,step} of data){
 const pol=p.map(BigInt),D=BigInt(d),t1=BigInt(t0),h=BigInt(step);
 const r=rail?148683n:223017n,N=371712n*D;
 if(pol.length!==7||pol[6]<=0n)throw Error('degree');
 for(let j=0;j<=6;j++){
  let z=0n;
  for(let i=j;i<=6;i++)z+=pol[i]*choose(i,j)*t1**BigInt(i-j)*h**BigInt(j);
  if((z-(j===0?D*r:0n))%N)throw Error('progression coefficient');
 }
 for(let i=0;i<8;i++){
  const [a,b]=centers[rail][ord[i]];
  if(b*evalP(pol,BigInt(n[i]))+a*D!==0n)throw Error('interpolation');
 }
 const t=t1+10n*h,M=evalP(pol,t)/D,hit=Array(10).fill(0);
 for(let i=0;i<10;i++){
  const [a,b,d0]=T[i],d=rail?12n*(a-b)-d0:d0,m=(a*M+d)/b;
  if(a*M+d!==b*m||m%1536n!==(rail?1227n:297n))throw Error('order');
  for(let j=1n;j<=3n;j++)for(let s=0n;s<12n*j;s++){
   const P=j*m+s;if(P>=4n*M)continue;
   const k=centers[rail].findIndex(([u,v])=>v*(j*d+b*s)===u*j*a);
   if(k<0)continue;
   const e=abs(t-BigInt(n[ord.indexOf(k)])),div=e/g(e,b*D);
   if(P%div||P/div>=M||div>=M||((P%m)^(P%(m+12n)))%2n!==1n)
    throw Error('physical cell');
   hit[i]++;
  }
 }
 if(hit.some(x=>x<3))throw Error('coverage');
 console.log({rail,degree:6,hit});
}

```
