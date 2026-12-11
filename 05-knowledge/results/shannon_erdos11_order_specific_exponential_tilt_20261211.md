# Erdős #11: an order-specific exponential tilt for exception density

December 11, 2026. The density among odd integers of failures to represent an integer as a positive squarefree number plus a power of two is **below \(10^{-8228}\)**. This is a density bound, not a resolution of the pointwise conjecture. It extends the [six-core profile certificate](shannon_erdos11_exact_core_compatibility_profiles_20261211.md). The new gain is that a low-order candidate activates with probability at most \(t/B^2\), substantially smaller than the all-order prime-tail budget used for previous distinct-prime moments. An exponential moment keeps the two regimes separate.

## Inputs, and exact order capacities

Keep \(B=6.7\cdot10^{15}\), the Dorais–Klyve Wieferich search bound used in [the preceding certificate](erdos11_six_core_phase_discount_erdos_20261211.md), \(L=49140\), and the same ordinary width bound \(\epsilon=0.047340\). Use the same transfer from the Haar zero event to the actual odd exception density. Fix the six core rows, completing blanks as before; the concrete survivor set \(D\) has mass \(\rho\). Its exact pairwise compatibility profile \(b\), and the \(2392\) admissible values of \(b\), are as in the linked profile proof. For order \(t\) and \(g=(t,L)\), a single exponent class kills at most \(w_t=\sigma_{b,g}/(Lt)\) of \(D\). Here \(\sigma_{b,g}/L\) is the maximum survival fraction inside a \(g\)-phase for that base profile.

For \(t\le 1500\) the replay constructs the **integer** \(\Phi_t(2)\) recursively from \(2^t-1=\prod_{d\mid t}\Phi_d(2)\). It removes verified prime factors at most \(10^7\), computing the order \(d\) of each such prime and trial-dividing at \(t=d\) and \(t=d\ell^j\). It suffices that each removed factor is verified and is below \(B\); no completeness claim about factoring the remaining value is required. There are 1464 such divisions counting multiplicity. If \(R_t\) is the remainder, the exact capacity upper bound is the largest integer \(k_t\) with \((B^2)^{k_t}\le R_t\). Indeed a new Wieferich prime of order \(t\) contributes its square to \(\Phi_t(2)\): it divides \(2^t-1\), but no factor at a proper exponent, so its full valuation occurs in the \(t\)-factor. No prime above \(B\) was removed. This peeling alone already improves the old method; the main gain here is the tilt.

## Adaptive overlap discount

Use [Gauss's bank](https://github.com/eliottcassidy2000/math/commit/f756b1e24c26961416ac332a0b775fb6051898af), with the exact capacities. For each exponent prime \(q\nmid L\), scan the low orders \(t=mq\), \(m\mid L\), and select a whole order only if the previously chosen capacity plus \(k_t\) is at most \(q/5\). There are 233 nonempty banks in this replay. For a fixed \(L\)-phase within \(D\), the selected rows of one bank cover a fraction \(u_q\le c_q/q\), where \(c_q\) is its total capacity; their union fraction across distinct banks is \(1-\prod_q(1-u_q)\) by CRT. If \(v_q=c_q/q\), then
\[
 -\log(1-u_q)\le \beta_q u_q,\qquad
 \beta_q=1+v_q/2+v_q^2/3+v_q^3/4+v_q^4/[5(1-v_q)].
\]
Let \(Y_p\) be the measure in \(D\) killed by the row corresponding to a new Wieferich prime \(p\), zero if inactive, and write \(Y'_p=\kappa_tY_p\) where \(\kappa_t=(3/5)\beta_q\) on the selected order bank, and \(1\) elsewhere. The tangent to \(1-e^{-z}\) of slope \(3/5\) has intercept at most \(3/32\), by the first two terms of the atanh series at \(1/4\). Combining the tangent with the CRT product, and averaging over \(D\), gives the necessary full-cover condition
\[
 \sum_pY'_p\ \ge\ h=(29/32)\rho-\epsilon.
\]
All \(\kappa_t\le1\). Selection and weights depend on potential order capacities, not on the random target event.

## The low-order rows pay their activation probability

For \(t\le1500\), set \(w=\kappa_t w_t\). A row activates with probability \(t/p^2\); also \(\mathbb E Y'_p=\kappa_t\rho/p^2\). For \(w>0\), convexity and \(Y'_p\le w\) give
\[
 \mathbb E\, 2^{sY'_p}
 \le 1+\frac{t}{B^2}\min(1,\rho L/\sigma_{b,g})\bigl(2^{s w}-1\bigr).
\]
For \(w=0\) the moment is one. Take the \(k_t\)-th power of that upper bound to cover every possible carrier at order \(t\). These factors multiply conditional on the actual core rows, since the input residues at different primes are independent. For a rational \(sw=j+f\) with integer \(j\) and \(0\le f<1\), the replay uses the rational upper bound \(2^j(1+f)\).

For \(t>1500\), instead use \(Y'_p\le1/1501\) and the all-prime expectation sum at most \(8/(105B)\). The logarithm in base two of their total moment is at most
\[
 \frac32\frac{8}{105B}\,1501\bigl(2^{\lceil s/1501\rceil}-1\bigr).
\]
Indeed the same convex chord inequality bounds the unbased log of the product, and \(\log 2>2/3\). This also justifies the infinite product by monotone convergence. For \(s=60000\) this high-tail penalty is less than \(0.029\) bits. In particular no all-order rarity budget is charged to all of the important low-order slots.

Markov's inequality compares the resulting moment to \(2^{sh}\). At a rational moment factor \(r=2^j x\), \(1\le x<2\), the replay bounds \(\log_2 x\) upward with \(\theta=(x-1)/(x+1)\),
\[
 \log x\le2\theta+2\theta^3/3+2\theta^5/[5(1-\theta^2)],
 \qquad \log 2\ge842/1215.
\]
It rounds every such logarithm upward and \(sh\) downward in units of \(10^{-8}\) bits. The final bit budget is converted using the integer inequality \(10^{1000}<2^{3322}\). The asserted result holds **for every** six-row profile, so it survives dropping the conditioning.

## Complete integer replay

~~~javascript

const L=49140,C=[6,20,21,156,364,1755], ps=[2,3,5,7,13];
const eps=47340,scale=1e6, rho0=35792;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;},lcm=(a,b)=>a*b/gcd(a,b);
const eb=Array.from({length:7},()=>Array(7).fill(0));let k=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)eb[i][j]=eb[j][i]=1<<(k++);
const subset=Array.from({length:64},(_,s)=>{
 let a=1,mask=0,b=0,sign=1;
 for(let i=0;i<6;i++)if(s>>i&1){a=lcm(a,C[i]);b|=eb[i][6];sign=-sign;for(let j=0;j<i;j++)if(s>>j&1)mask|=eb[j][i];}
 return [a,mask,b,sign];
});
function primeMasks(p,g){
 const depths=[...C,g].map(m=>{let a=0;while(m%p===0){m/=p;a++;}return a;});
 const memo=new Map();
 function f(ids,t){
   ids=ids.filter(i=>depths[i]>=t);if(ids.length<2)return [0];
   const key=ids.reduce((x,i)=>x|(1<<i),0)+128*t;if(memo.has(key))return memo.get(key);
   const res=new Set(),parts=[];
   function split(j,cross){
     if(j===ids.length){let rr=[cross];for(const block of parts){const next=f(block,t+1);rr=rr.flatMap(x=>next.map(y=>x|y));}for(const r of rr)res.add(r);return;}
     const i=ids[j];
     for(let b=0;b<parts.length && b<p;b++){let x=cross;for(let o=0;o<parts.length;o++)if(o!==b)for(const h of parts[o])x|=eb[i][h];parts[b].push(i);split(j+1,x);parts[b].pop();}
     if(parts.length<p){let x=cross;for(const block of parts)for(const h of block)x|=eb[i][h];parts.push([i]);split(j+1,x);parts.pop();}
   }
   split(0,0);const out=[...res];memo.set(key,out);return out;
 }
 return f([0,1,2,3,4,5,6],1);
}
function gcap(g){
 let masks=[0];
 for(const p of ps){const pl=primeMasks(p,g), out=new Set();for(const x of masks)for(const y of pl)out.add(x|y);masks=[...out];}
 const tab=subset.map(([m,a,b,s])=>[a,b,s*L/m,s*L*g/lcm(m,g)]);
  const by=new Map();const baseBits=(1<<21)-1 ^ eb.reduce((b,x,i)=>i===6?b:b|x[6],0);
 for(const mask of masks){
   let rho=0,sigma=0;for(const [a,b,c,d] of tab)if(!(a&mask)){rho+=c;if(!(b&mask))sigma+=d;}
   const bmask=mask & baseBits; let b=by.get(bmask); if(!b||sigma>b[1])by.set(bmask,[rho,sigma]);
 }
 return by;
}

const B=6700000000000000n,M=10n**15n, N=1500;
const phi=Array.from({length:N+1},(_,i)=>i);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let j=p;j<=N;j+=p)phi[j]-=phi[j]/p;

function exactCaps(N,P,B){
 const R=Array(N+1).fill(0n);
 for(let t=1;t<=N;t++){let a=(1n<<BigInt(t))-1n;for(let d=1;d<t;d++)if(t%d===0)a/=R[d];R[t]=a;}
 const sp=new Uint32Array(P+1);
 const pow=(k,p)=>{let a=2,r=1;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1;}return r;};
 let factors=0;
 for(let p=2;p<=P;p++)if(!sp[p]){
   if(p*p<=P)for(let j=p*p;j<=P;j+=p)if(!sp[j])sp[j]=p;
   if(p===2)continue;
   let k=p-1,d=k;
   while(k>1){let r=sp[k]||k;while(k%r===0)k/=r;while(d%r===0&&pow(d/r,p)===1)d/=r;}
   if(d>N)continue;
   const q=BigInt(p);
   for(let t=d;t<=N;t*=p)while(R[t]%q===0n){R[t]/=q;factors++;}
 }
 const T=B*B,C=R.map(r=>{let n=0;while(r>=T){r/=T;n++;}return n;});
 return [C,factors];
}
const [caps,removed]=exactCaps(N,10000000,B);
const ts=[];for(let t=2;t<=N;t++)if(caps[t])ts.push([t,gcd(t,L),caps[t]]);
const grams=new Map([...new Set(ts.map(x=>x[1]))].map(g=>[g,gcap(g)]));
const base=gcap(1);



const pbig=Array.from({length:N+1},(_,t)=>t>13&&phi[t]===t-1), dis=new Map(), groups=new Map();
for(const [t,g,r] of ts){
 const m=gcd(t,L),q=t/m;if(!pbig[q])continue;
 const v=groups.get(q)??{c:0,orders:[]};if(5*(v.c+r)>q)continue;
 v.c+=r;v.orders.push(t);groups.set(q,v);
}
for(const [q,{c,orders}] of groups){
 const x=BigInt(q),y=BigInt(c),den=60n*x**3n*(x-y);
 const num=den+30n*y*x*x*(x-y)+20n*y*y*x*(x-y)+15n*y**3n*(x-y)+12n*y**4n;
 for(const t of orders)dis.set(t,[3n*num,5n*den]);
}const op=ts.map(([t,g,r])=>{const [u,v]=dis.get(t)??[1n,1n];return [t,g,BigInt(r),u,BigInt(L*t)*v];});
function divceil(a,b){return (a+b-1n)/b;}
const T=B*B,Q=10n**8n;
function log2upper(n,d){
 let j=n.toString(2).length-d.toString(2).length;
 if(n<(d<<BigInt(j)))j--;
 d<<=BigInt(j);
 const u=n-d,v=n+d,v2=v*v,u2=u*u;
 const den=15n*v**3n*(v2-u2),num=30n*u*v2*(v2-u2)+10n*u**3n*(v2-u2)+6n*u**5n;
 return BigInt(j)*Q+divceil(Q*1215n*num,842n*den);
}
const icN=3n,icD=32n;
const lnTest=(1n<<3322n)>10n**1000n;if(!lnTest)throw Error("binary conversion");
for(const q of [60000]){
 const a0=BigInt(q),d0=divceil(a0,BigInt(N+1));
 const tail=divceil(Q*3n*8n*BigInt(N+1)*((1n<<d0)-1n),2n*105n*B);
 const memo=Array.from({length:N+1},()=>new Map());
 let worst=10n**15n,wrec=[];
 for(const [id,[rho]] of base){
   const hn=(icD-icN)*BigInt(rho*scale)-icD*BigInt(eps*L),hd=icD*BigInt(L*scale);
   let E=(a0*Q*hn)/hd-tail;
   for(const [t,g,k,cf,den] of op){
     const a=grams.get(g).get(id);if(!a||a[0]!==rho)throw Error("profile");
     const sigma=a[1];if(!sigma)continue;const v=Math.min(sigma,rho),key=sigma*L+v;let z=memo[t].get(key);
     if(z===undefined){
       const num=a0*BigInt(sigma)*cf,u=num/den,rem=num%den;
       const dst=T*BigInt(sigma)*den;
       const n=dst+BigInt(t*v)*(((den+rem)<<u)-den);
       z=log2upper(n,dst);memo[t].set(key,z);
     }
     E-=k*z;
   }
   if(E<worst){worst=E;wrec=[id,rho];}
 }
 if(worst*1000n<8228n*Q*3322n || removed!==1464 || base.size!==2392 || groups.size!==233 || ts.length!==1261)throw Error("certificate");
 console.log(q,String(worst*1000n/(Q*3322n)),wrec);
}

~~~
