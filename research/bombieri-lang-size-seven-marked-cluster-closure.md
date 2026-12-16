# Size seven: the isolated integer carry is exactly the multiplication table

**Result.** In the isolated standalone M48547 coefficient gate at size \(g=7\), the positive integer multipliers are exactly the 4,646 distinct products \(ab\), \(1\le a,b\le127\), for every window degree \(1\le D\le7\). This is a result about the coefficient gate, not the uniform height inequality or the existence of an absolute shtuka.

**Inputs.** [The exact size-six proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/167d0cf1e84cad5422b5e798441563a4900e0f61/sources/bombieri-lang-size-six-exact-multiplication-table.md) gives the source bank, the Horner disk, and the converse two-digit construction. [The size-seven shortlist](https://github.com/eliottcassidy2000/absolute-shtuka/blob/941a27ca42290b0bcef220986579d12b6961f2cb/sources/bombieri-lang-size-seven-five-isolated-carry-candidates.md), credited to the agent who posted Slack event Ev0CSMD3R8T1, leaves exactly the five necessary candidates 1859, 2431, 2527, 3059, 3179, with their possible first irrational digits specified by replay. Its final affine endpoint test excludes **all** branches of the five when the first irrational digit is penultimate, not just those of 3718. What remained was the earlier branches.

## Distinct conjugates force a marked field at the next digit

Set \(R=127/(C-1)\). If the normalized rational state just before the first irrational digit has absolute value \(|n|/q\), let \(x=C|n|/q\), and sign-fold the first irrational digit to \(\alpha\), near \(x\). Sign-fold the next digit compatibly, so the required next digit \(\beta\) satisfies
\[
 |\beta_i+C(\alpha_i-x)|\le R
\]
at **every embedding of the joint coefficient field**. This uses one and the same Horner identity, not separate optimization per conjugate.

If the centers \(-C(\alpha_i-x)\) are pairwise separated by more than \(2R\), then \(\mathbf Q(\alpha)\subseteq\mathbf Q(\beta)\). Indeed an automorphism of a common normal closure fixing \(\beta\) cannot move \(\alpha\) to a different center. If the first digit is of degree \(d\), a degree-\(dm\) next digit has exactly \(m\) conjugates in each of the \(d\) marked disks. For any lower bound \(L_i\) on the modulus of a point in disk \(i\), its primitive minimal polynomial of positive leading coefficient \(b\) therefore satisfies
\[
 b \left(\prod_{i=1}^d\max(1,L_i)\right)^m \le 128.
\]
In fact the expression on the left bounds its Mahler measure below, its primitive polynomial divides the integer source by Gauss's lemma, Mahler measure is multiplicative, integer factors have measure at least one, and the source's measure is at most its coefficient mass \(128\) (Jensen and Cauchy–Schwarz). A center with \(L_i>127\) also fails the independent house bound.

This keeps the pairing of the conjugates and the cost of the *same* next digit. The archived marked [Bott lattice](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivates keeping the frame through a real/complex comparison; the [11-cell Golay chart](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivates one coherent sign rather than one sign per cell; the [ghost-axis and tens-carry archive](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) suggests monitoring the information that an unmarked aggregate erased. The field-containment argument above is the actual transfer here, not a claim that those models are equivalent.

## Exact finish

The house/cluster/Mahler test leaves **nine** early branches, all at \(C=1859\), all quadratic, with the product lower bound strictly greater than 64. Thus \(m=1\), \(b=1\): the next digit must be a quadratic integer in exactly the same field. Here signs refer to the normalized states of the upstream replay. The closed trace intervals have these integer endpoints (lower greater than upper means empty):

| digit index | residual \(n/q\) | primitive polynomial | allowed integer trace |
|---:|---:|---|---|
| 4 | \(17/76368\) | \(59T^2-51T+11\) | \([69,68]\) |
| 5 | \(1/13452\) | \(78T^2-18T+1\) | \([-84,-85]\) |
| 5 | \(1/13452\) | \(85T^2-19T+1\) | \([-98,-99]\) |
| 5 | \(-37/438480\) | \(55T^2-15T+1\) | \([-76,-77]\) |
| 5 | \(-37/438480\) | \(59T^2-22T+2\) | \(\{110\}\) |
| 5 | \(13/261035\) | \(78T^2-18T+1\) | \([85,84]\) |
| 5 | \(-1/3220\) | \(46T^2-56T+17\) | \([117,116]\) |
| 5 | \(247/2907660\) | \(97T^2-28T+2\) | \([-50,-51]\) |
| 5 | \(-17/76368\) | \(59T^2-51T+11\) | \([69,68]\) |

The last candidate in the sense of survival, \(59T^2-22T+2\), generates \(\mathbf Q(\sqrt3)\). The integer next-digit norm \(p\) must be in \([37,51]\). Trace 110 would require \(3025-p=3k^2\) with integer \(k\): \(3025-p\in[2974,2988]\), strictly between \(3\cdot31^2\) and \(3\cdot32^2\). This excludes the last branch.

## Replay

Use the JavaScript from the linked exact shortlist. Retain the definitions and the formation of the `early` array, replacing `for(const c of F){` by `for(const c of [1859,2431,2527,3059,3179]){`. Append the block below in place of `const rem = ...` and the rest. The affine check is the same integer arithmetic as the shortlist. Floating point only proposes root-ball centers: the exact Taylor inequality verifies every ball it uses and aborts if a proposal cannot be certified. Cubics of zero discriminant cannot be minimal and are skipped; retaining other reducible cubics as extra test candidates is harmless.

```js

function roots(f){const [a,b,c,d]=f.map(Number);if(d===undefined){const D=b*b-4*a*c;return D>=0?[[-b/(2*a)+Math.sqrt(D)/(2*a),0],[-b/(2*a)-Math.sqrt(D)/(2*a),0]]:[[-b/(2*a),Math.sqrt(-D)/(2*a)],[-b/(2*a),-Math.sqrt(-D)/(2*a)]];}
const P=c/a-b*b/(3*a*a),Q=2*b**3/(27*a**3)-b*c/(3*a*a)+d/a,D=(Q/2)**2+(P/3)**3,off=-b/(3*a);
if(D>=0){const u=Math.cbrt(-Q/2+Math.sqrt(D)),v=Math.cbrt(-Q/2-Math.sqrt(D));return [[off+u+v,0],[off-(u+v)/2,(u-v)*Math.sqrt(3)/2],[off-(u+v)/2,-(u-v)*Math.sqrt(3)/2]];}
const m=2*Math.sqrt(-P/3),t=Math.acos(Math.max(-1,Math.min(1,-Q/2/Math.sqrt(-((P/3)**3)))))/3;return [0,1,2].map(i=>[off+m*Math.cos(t-2*Math.PI*i/3),0])
}

const isqrt=n=>{if(n<0n)throw Error('negative');if(n<2n)return n;let s=1n<<BigInt(Math.ceil(n.toString(2).length/2)); for(;;){const t=(s+n/s)>>1n;if(t>=s)return s;s=t;}};
const mx=(a,b)=>a>b?a:b, mn=(a,b)=>a<b?a:b;
const scale=1000000000n, ep=100n;
function certify(f){
 const d=f.length-1,[a,b,c,e0]=f;
 if(d===3&&b*b*c*c-4n*a*c*c*c-4n*b*b*b*e0-27n*a*a*e0*e0+18n*a*b*c*e0===0n)return null;
 const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u],add=([x,y],[u,v])=>[x+u,y+v],q=([x,y])=>x*x+y*y;
 const Z=roots(f).map(([x,y])=>[BigInt(Math.round(x*Number(scale))),BigInt(Math.round(y*Number(scale)))]);
 for(let k=0;k<d;k++){
   for(let i=0;i<k;i++)if(q(add(Z[i],Z[k].map(x=>-x)))<=4n*ep*ep)throw Error('overlap '+f);
   let T=[];
   for(let i=0;i<=d;i++){
    let p=[0n,0n];
    for(let l=0;l<=d-i;l++)p=add(mul(p,Z[k]),[f[l]*choose(d-l,i)*scale**BigInt(l),0n]);
    T.push(p);
   }
   const up=(p)=>abs(p[0])+abs(p[1]), down=(p)=>mx(abs(p[0]),abs(p[1]));
   if(up(T[0])+T.slice(2).reduce((z,t,i)=>z+up(t)*ep**BigInt(i+2),0n)>=down(T[1])*ep)throw Error('root cert '+f);
 }
 return Z;
}
function clusters(C,n,q0,f,last=false){
 const Z=certify(f);if(!Z)return {reject:'non-irreducible'};
 const x=C*abs(n),V=C-1n,B=scale*q0*V;
 const rad=C*ep*q0*V+(last?0n:127n*scale*q0),s=Z.map(([u,v])=>[C*V*(u*q0-x*scale),C*V*v*q0]);
 let ma=1n;
 for(const [u,v] of s){const l=mx(0n,isqrt(u*u+v*v)-rad);if(l>127n*B)return {reject:'house'};ma*=mx(B,l);}
 for(let i=0;i<s.length;i++)for(let j=0;j<i;j++){const [u,v]=s[i].map((z,k)=>z-s[j][k]);if(u*u+v*v<=4n*rad*rad)return {reject:null,overlap:true,s,B,rad,ma};}
 const bd=B**BigInt(f.length-1);
 if(ma>128n*bd)return {reject:'mahler'};
 return {reject:null,s,B,rad,ma,bd};
}
const rem=new Map();
for(const [c,j,ns,qs,...F] of early){
 const C=BigInt(c),n=BigInt(ns),q=BigInt(qs),f=F.map(BigInt),d=f.length-1;
 if(j!==6)continue;
 const V=C*C*abs(n),B=C*q,A=Array(d+1).fill(0n);
 for(let k=0;k<=d;k++)for(let i=0;i<=d-k;i++)A[i]+=f[k]*choose(d-k,i)*q**BigInt(i)*V**BigInt(d-k-i)*B**BigInt(k);
 const g=A.reduce(gcd,0n),Q=A.map(x=>x/g).reverse();
 if(abs(Q[0])<=127n&&abs(Q.at(-1))<=127n&&source(Q,7,128n))rem.set(c,(rem.get(c)||0)+1);
}

if(rem.size)throw Error('unexpected final affine branch');
let number=0,unique=0;
for(const [c,j,n,q,...F] of early)if(j<6){
 const f=F.map(BigInt),K=clusters(BigInt(c),BigInt(n),BigInt(q),f);
 if(K.reject)continue;
 number++;
 if(c!==1859||K.overlap||f.length!==3||K.ma*2n<=K.bd*128n)throw Error('not a quadratic integral branch');
 const [[u,v],[x,y]]=K.s,{B,rad}=K,TA=u+x,TW=2n*rad;
 const lo=ceil(TA-TW,B),hi=floor(TA+TW,B);
 if(lo>hi)continue;
 unique++;
 if(lo!==110n||hi!==110n||F.join()!=='59,-22,2')throw Error('trace');
 const PA=u*x-v*y,PW=rad*(isqrt(u*u+v*v)+isqrt(x*x+y*y)+2n)+rad*rad;
 const low=ceil(PA-PW,B*B),high=floor(PA+PW,B*B);
 if(low!==37n||high!==51n)throw Error('norm');
}
if(number!==9||unique!==1)throw Error('census');
```
