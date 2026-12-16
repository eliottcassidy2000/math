# Size six has exactly the 63 by 63 multiplication-table spectrum

The [size-five closure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b0aa5ccfe1392e397b5af33bc1e1ea02aaabe5f5/sources/bombieri-lang-size-five-exact-table-irrational-last-pair.md) extends to **size six** in the actual individual coefficient gate: exactly **1,237** positive integers are admitted as isolated carry multipliers, the distinct products of two positive integers at most 63. This holds for every allowed carry degree 1 through 6, and allows all algebraic coefficients passing the original annihilator charge. It does not describe what a multivariable donor ideal can generate after localization.

The general [valuation and endpoint exclusions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa91b560320b004ab9417dc6ace7556b19c30fd1/sources/bombieri-lang-multiterm-carry-size-four-exact-spectrum.md), together with the [two-numerator Horner fence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ce799519c9d5cf2b7515336af6c3e3c2ee4fc02c/sources/bombieri-lang-upper-table-two-numerator-horner-fence.md), leave 22 cases. The proof closes them without assuming that the primitive minimal polynomial inherits the mass cap.

## Three filters, then two explicit quadratics

Take M=63 and R=M/(C−1). A nonzero equal-exponent block has degree in C at most six. The leading digit has all conjugates of magnitude less than R, so it is rational: otherwise its minimal-polynomial constant coefficient has magnitude <MR²<1 at every candidate C≥845. Keep the subsequent exact rational Horner states, always with residual magnitude less than R. If the next digit can be irrational, each of its conjugates must lie in the radius-R disk centered at minus C times the current rational residual. Negating the digit folds the center to x≥0.

1. **Vandermonde disk bound.** If all d roots are at distance at most R from x and the leading coefficient is a, translate the roots by x before applying Hadamard's determinant inequality to the columns of the Vandermonde. It gives (|\mathrm{disc}(f)|≤a^{2d-2}d^d R^{d(d-1)}). Also the constant coefficient bounds the product of root magnitudes on both sides, and the root sum lies in an explicit real interval. An irreducible quadratic has discriminant magnitude at least 3, since its discriminant is 0 or 1 mod 4 and cannot be a square. These tests leave just 847, 1105 and 1183 with any possible irrational digit.
2. **Enumerate the shifted polynomial, not the original coefficient box.** The j-th coefficient of f(T+x) has magnitude at most (a\binom d j R^j). When the first j−1 original coefficients are known, this shifted coefficient is the next original integer coefficient plus a known rational number. Thus each interval is very short. For every primitive candidate f, test whether it actually divides an integer source polynomial of degree at most six and mass at most 64. By Gauss's lemma the multiplier is integral. Build the multiplier's coefficients from the leading end, subtracting the exact already-determined convolution mass at each step. The test tries every possible multiplier degree, and the tail is charged exactly. A source T-power can be removed first, as f has nonzero constant. Quadratics with square discriminant are then discarded as rational.
3. **Only one state still has any irrational candidates.** It is C=847, after one leading digit and three more rational digits, at residual −1/1092. The candidate quadratics for the folded next digit are exactly `17T²−26T+10` and `19T²−29T+11` in the outer search. For both, an exact Taylor bound excludes every root from the disk of radius 9/C about x=C/1092. Thus the *following* digit has all conjugates of magnitude greater than 9−R>√63 and must be rational, by its primitive constant term. But the two conjugates of the quadratic yield following-digit centers separated by more than 2R (their spacing before multiplication is at least 1/a). One rational digit cannot be in both disks. So this state cannot branch irrationally either.

The rational-state search never reaches zero for any of the 22 cases. All table entries already have a two-term witness of degree D, so there is no remaining case.

## Integer-only JavaScript replay

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const abs=a=>a<0n?-a:a;
function bank(M){const Q=[];for(let b=1n;b<=M;b++)for(let a=-(M+1n-b);a<=M+1n-b;a++)if(gcd(a,b)===1n)Q.push([a,b]);return Q.sort(([a,b],[c,d])=>a*d<c*b?-1:a*d>c*b?1:0);}
function first(A,cmp){let l=0,r=A.length;while(l<r){const j=(l+r)>>1;if(cmp(A[j]))r=j;else l=j+1;}return l;}
function gate(C0,g){
 const C=BigInt(C0),M=(1n<<BigInt(g))-1n, V=C-1n,Q=bank(M);const mag=[];
 let st=new Map(Q.slice(first(Q,([a])=>a>0n),first(Q,([a,b])=>a*V>=M*b)).map(a=>[a.join(),a]));
 const sizes=[st.size];const info=[];let zero=[];
 for(let j=1;j<=g&&st.size;j++){
  const next=new Map();
  for(const [n,q] of st.values()){
   const A=C*abs(n), D=q*V, r=M*q,lo=A*V-r, hi=A*V+r;
   if(j<g){
    let types=[];
    for(let d=2n;d<=BigInt(g);d++)for(let a=1n;a<=M;a++){
     if(lo>0n&&a*lo**d>M*D**d||a*hi**d<D**d)continue;
     const ub=a**(2n*d-2n)*d**d*r**(d*(d-1n)),db=D**(d*(d-1n));
     if(ub<(d===2n?3n:1n)*db)continue;
     const tl=(a*d*lo>=0n?(a*d*lo+D-1n)/D:a*d*lo/D),th=a*d*hi/D;
     if(tl>th)continue;
     types.push([Number(d),Number(a)]);
    }
    if(types.length)info.push([j,String(n),String(q),types]);
   }
   let low=-C*n*V-M*q,high=-C*n*V+M*q;
   for(let i=first(Q,([a,b])=>a*D>low*b);i<Q.length;i++){
    let [a,b]=Q[i];if(a*D>=high*b)break;
    const u=C*n*b+a*q,v=q*b;
    if(!u){zero.push([j,String(n),String(q),String(a),String(b)]);continue;}
    const d=gcd(u,v),x=u/d,y=v/d;next.set(x+','+y,[x,y]);
   }
  }
  st=next;sizes.push(st.size);
 }
 return {C:C0,sizes,info,zero};
}
const floor=(a,b)=>a<0n?(a-b+1n)/b:a/b, ceil=(a,b)=>-floor(-a,b);
function choose(n,k){let s=1n;for(let j=1;j<=k;j++)s=s*BigInt(n-j+1)/BigInt(j);return s;}
function fromDisk(C,n,q,d,a,M){
 const mid=C*abs(n)*(C-1n),rad=M*q,den=q*(C-1n),w=[a],res=[];
 function rec(j){
  if(j>d){if(w.at(-1)&&w.reduce(gcd,0n)===1n)res.push(w.slice());return;}
  const J=BigInt(j),Q=den**J;
  let value=0n;for(let l=0;l<j;l++)value+=w[l]*choose(d-l,j-l)*mid**BigInt(j-l)*den**BigInt(l);
  const rho=a*choose(d,j)*rad**J;
  let lo=ceil(-rho-value,Q),hi=floor(rho-value,Q);
  if(j===d){if(lo < -M)lo=-M;if(hi>M)hi=M;}
  for(let c=lo;c<=hi;c++){w.push(c);rec(j+1);w.pop();}
 }
 rec(1);return res;
}
function source(f,g,cap){
 const d=f.length-1, head=f[0], max=g-d;
 for(let k=0;k<=max;k++){
  const b=[];
  function search(i,H){
   if(i===k+1){
     if(!b.at(-1))return null;
     for(let j=i;j<=k+d;j++){let z=0n;for(let l=1;l<=d&&l<=j;l++)if(j-l<=k)z+=f[l]*b[j-l];H-=abs(z);}return H>=0n?b.slice():null;
   }
   let d0=0n;for(let j=1;j<=d&&j<=i;j++)d0+=f[j]*b[i-j];
   let lo=ceil(-H-d0,head),hi=floor(H-d0,head);if(i===0&&lo<1n)lo=1n;
   for(let c=lo;c<=hi;c++){b.push(c);const ok=search(i+1,H-abs(head*c+d0));b.pop();if(ok)return ok;}
   return null;
  }
  const h=search(0,cap);if(h)return h;
 }
 return null;
}

const M=63, T=new Set();
for(let a=1;a<=M;a++)for(let b=1;b<=M;b++)T.add(a*b);
const residual=[];
for(let C=M+1;C<=M*M;C++)if(!T.has(C)){
  let n=C,F=[];
  for(let p=2;p<=n;p++)if(n%p===0){let e=0,B=0;while(n%p===0){n/=p;e++;}for(let x=p;x<=M;x*=p)B++;F.push([e,B]);}
  if(F.some(([e,B])=>e>2*B)||F.every(([e,B])=>e>=B))continue;
  if(2*C>M*M+2)continue;
  if((2*C-M*(M-1))*(C-1)>2*M*M&&(C-1)**2>M**3)continue;
  residual.push(C);
}
if(T.size!==1237||residual.length!==22)throw Error('outer spectrum');
const sorted=[],early=[];
for(const c of residual){
 const r=gate(c,6);if(r.zero.length)throw Error('rational relation '+c);
 if(r.info.length)sorted.push(c);
 for(const [j,n,q,types] of r.info)for(const [d,a] of types){
  for(const f of fromDisk(BigInt(c),BigInt(n),BigInt(q),d,BigInt(a),63n)){
   if(!source(f,6,64n))continue;
   if(d!==2)throw Error('higher degree candidate');
   const [a,b,d0]=f,Delta=b*b-4n*a*d0;
   if(Delta>=0n&&Array.from({length:Number(Delta)+1},(_,i)=>BigInt(i)).some(x=>x*x===Delta))continue;
   if(c!==847||j!==4||n!=='-1'||q!=='1092')throw Error('unresolved '+[c,j,n,q,f]);
   early.push(f.map(String).join());
   // No root lies in the disk of radius 9/C around the same center.
   const C=BigInt(c),Q=BigInt(q),X=C*abs(BigInt(n)),p=a*X*X+b*X*Q+d0*Q*Q,dp=2n*a*X+b*Q;
   if(abs(p)*C*C<=abs(dp)*9n*C*Q+81n*a*Q*Q)throw Error('root could approach center');
   // Root spacing at least 1/a, so the next conjugate centers are separated.
   if(C*(C-1n)<=126n*a)throw Error('close conjugates');
  }
 }
}
if(sorted.join()!=='847,1105,1183'||early.join(';')!=='17,-26,10;19,-29,11')throw Error('irrational spectrum');

```
