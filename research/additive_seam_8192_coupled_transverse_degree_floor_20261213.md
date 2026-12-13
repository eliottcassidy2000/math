# The 8,192-row seam: a refined 4,189,594–4,190,208 bracket

The unrestricted binary additive seam now has lower bound **4,189,594** at 8,192 rows. The three-bit pullback gives the upper bound **4,190,208**. The remaining gap is 614. The new calculation preserves the relationship between the average number of bad pairs in a high direction and the available transverse degree budget, rather than minimizing those two quantities separately.

## Inputs and two direction bands

Use [Fermat's 4,096-row optimum and post-minimum floor](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md), and [Euler's convex caps for both fiber graphs](https://github.com/eliottcassidy2000/math/blob/4dedd6788c8f6cb16c7c88d690c83f231d8a3097/research/additive_seam_exact_2048_bad_partner_constraint_20261213.md). An optimal 4,096-half already forces 4,190,208 by the cross-cost theorem. Otherwise H=1,046,554 is the minimum on every affine half.

Suppose total M≤B=4,189,592. Half averaging on each direction gives m_d≤B−4H=3376. The recurrence below excludes direction counts 387,…,2892, leaving low m≤386 and high m≥2893. At least one high direction exists by the average half count. In the unrepaired Walsh code, the triangle inequality gives m_(d+e)≥m_d+m_e−(M−4H)≥2410 for distinct high directions, which must again be high. So the high directions plus zero form U. Summing direction counts leaves only u=|U|=512 or 1024; the replay verifies the short arithmetic.

## Keep the transverse budget coupled to the high mean

Write b=u−1, z for the average m_d over high directions, X=M−bz for the total number of bad transverse pairs, and N=q(q/u−1) for the number of vertex–foreign-coset degree slots. They have total 2X. Let S_N(X) be the minimum sum of their binomial(degree,2), obtained by balancing all slots:
    S_N(X) = k(2X−N(k+1)/2),    k=floor(2X/N).
The formula extends as a continuous convex piecewise-linear function.

Fermat’s adjacent-pair cancellation bound gives
    X−S_N(X)/b ≥ mean_{d high} p(m_d),
    p(t)=t(q−2t)(1−u/q)/2.
Concavity of p bounds the right side below by the chord L(z) joining p(2893) and p(3376). Meanwhile X≤B−bz. Over the whole feasible range the function X−S_N(X)/b increases: its slope is 1−2k/b, positive for both u. Therefore a necessary condition is
    B−bz−S_N(B−bz)/b−L(z) ≥ 0.
Put Y=B−bz. As a function of Y the left side has slope 1−2k/b+L'/b. Here L'<−b for both u, so the maximum occurs at the *smallest* Y, namely z=3376. Its value is strictly negative in both cases (less than −2983 for u=512 and less than −1,408,688 for u=1024). The exact replay uses integer-scaled inequalities. This rules out M≤4,189,592; odd totals are impossible by affine-plane parity.

This is a tightened lower bound, not an attainment claim or a solution at 8,192 rows.

## Replay

```js


const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=10;
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-2);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}

const q=8192,H=1046554,limit=4189592,l=2893,s=386,h=limit-4*H;
const f=model(13).f;
for(let m=s+1;m<l;m++)if(f(m)<=limit)throw Error('band '+m);
const sizes=[];
for(let u=2;u<=q;u*=2){const b=u-1;
 if(s*(q-u)+h*b>=4*H+l&&l*b<=limit)sizes.push(u);
}
if(sizes.join()!=='512,1024')throw Error('sizes '+sizes);
for(let u of sizes){const b=u-1,N=q*(q/u-1);
const xlo=limit-b*h,xhi=limit-b*l;
const p4=m=>2*m*(q-2*m)*(q-u)/q;
const k=Math.floor(2*xlo/N),S=k*(2*xlo-N*(k+1)/2);
const margin4=4*b*xlo-4*S-b*p4(h);
if(2*Math.floor(2*xhi/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)||margin4>=0)throw Error('certificate '+[u,margin4]);
console.log({u,margin4,xlo,xhi});
}

```
