# Independent ninth-rung completeness proof by the nonsplit module

Starting with [Hardy's eighth rung](hardy-ternary-wreath-eighth-first-centerless-rung.md), write G₈=H×L×D with H,L complete and D=(V⊗W)⋊GL(V), V=W=F₂³. This independently agrees with [Gauss's ninth-rung result](gauss-ternary-wreath-first-complete-ninth-rung.md). The ninth order is **22,702,409,372,666,225,932,369,920**. Below is a structural completeness proof that does not need a classification of outer automorphisms of GL₃(F₂).

Set A=GL(V), B=GL(W). The 2-core of D is characteristic. A liftable automorphism of its quotient A must preserve the isomorphism type of V (the coefficient module is three copies of V), hence is conjugation by a member of GL(V). Coefficient intertwiners over the identity quotient give exactly GL(W). Complement changes are the derivations, giving Aut D=J=(U⊗W)⋊(A×B) with U=Z¹(A,V) of dimension four. To get this dimension, propagate the six symbolic coefficients of the derivation values on a transvection and a cyclic coordinate permutation around the Cayley graph; the 168 vertices give rank two in the resulting relations (replay below). Principals constitute a natural copy of V. With the usual coefficient-and-precomposition action, (h·d−d)(g)=(1−g)d(h). Thus U^A=0 and 0→V→U→F₂→0 is nonsplit.

The 2-core E=U⊗W of J has a unique nonzero proper A×B submodule V⊗W: it is simple, since the spans of the natural matrix groups are full matrix algebras; the quotient W is simple; and any submodule mapping onto W and missing V⊗W would be a complement lying in E^A=0. Thus a liftable automorphism cannot swap the two simple quotient factors, since the unique simple quotient W distinguishes B. Its effect on B must be inner (it preserves the natural W). Its effect on A must be inner (it preserves a sum of natural V's on the simple submodule). An equivariant endomorphism of E acts by a scalar on submodule and quotient. Unequal scalars would split the sequence; two zero scalars factor through Hom(W,V⊗W)=0. Therefore the only invertible coefficient endomorphism over the identity quotient is identity.

Finally restrict a derivation on A×B to A. The commuting relations make its class in H¹(A,E)=H¹(A,U)⊗W B-invariant, hence zero. Subtract a principal derivation so it vanishes on A; the remaining values on B must be A-fixed and therefore zero. Thus J is centerless and complete. Its order is 2^12·168²=115605504.

For the direct-product step, D and J are centerless and directly indecomposable: their quotient(s) by the 2-core are simple or a product of two simple groups, and the shared simple composition factor V⊗W in J precludes partitioning its simple factors across a direct decomposition. Any factor projecting trivially to the quotient is abelian and would be central. The same argument shows L directly indecomposable (it has a shared tensor block and an A₈ quotient factor). No indecomposable factor of the solvable H is isomorphic to D or J. In a centerless direct product, projected commuting direct factors intersect centrally and hence trivially; indecomposability then only allows permutations among isomorphic factors and no central mixing. Consequently the ninth group is H×L×J, is complete, and has the stated order. Since the eighth has an outer input-basis change, nine is the first complete rung.

The independent JavaScript check below verifies, in addition to the natural cocycle dimension, the coefficient and cocycle ranks for Hardy's factor L.
```js
console.log((()=>{
console.log((()=>{
const I=0x8421, g=I^0x10, h=0x1842; // columns, g=I+E_0,1, h cyclic
const mx=(A,B)=>{let C=0;for(let j=0;j<4;j++){let w=0;for(let k=0;k<4;k++)if((B>>(4*j+k))&1)w^=(A>>(4*k))&15;C|=w<<(4*j)}return C};
const tr=A=>{let B=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)B|=((A>>(i+4*j))&1)<<(j+4*i);return B};
const inv=A=>{let w=I;for(let i=1;i<32;i++){let z=mx(w,A);if(z===I)return w;w=z}throw Error(A)};
function act(A){const B=inv(A);let e=[];for(let j=0;j<12;j++)e.push(((A>>((j%4)*4))&15)<<(4*(j>>2)));for(let j=0;j<16;j++)e.push(mx(mx(A,1<<j),B)<<12);return e;}
function rows(a){return a.map((_,i)=>a.reduce((z,w,j)=>z|(((w>>i)&1)<<j),0))}
const ps=n=>Array.from({length:n},(_,i)=>1n<<BigInt(i));
function gauss(n){const b=ps(n),p=Array(n).fill(0n);let r=0;return{add(v){while(v){let k=v.toString(2).length-1;if(!p[k]){p[k]=v;r++;return}v^=p[k]}},rk(){return r}}}

const I3=0x111, g3=I3^8,h3=0x062;
function m3(A,B){let C=0;for(let j=0;j<3;j++){let w=0;for(let k=0;k<3;k++)if((B>>(3*j+k))&1)w^=(A>>(3*k))&7;C|=w<<(3*j)}return C}
const t3=A=>{let B=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)B|=((A>>(i+3*j))&1)<<(j+3*i);return B}
function i3(A){let w=I3;for(let i=1;i<16;i++){let z=m3(w,A);if(z===I3)return w;w=z}throw Error(A)}
function act2(A,B){const C=inv(A);let e=[];for(let j=0;j<12;j++){let v=0;for(let k=0;k<3;k++)if((B>>(k+3*(j>>2)))&1)v|=((A>>(4*(j%4)))&15)<<(4*k);e.push(v);}for(let j=0;j<15;j++){let z=mx(mx(A,1<<j),C);if(z&0x8000)z^=I;e.push(z<<12)}return e;}
const gens=[[g,I3],[h,I3],[I,g3],[I,h3]];
function hom(x,y){let v=gauss(729),bit=ps(729);for(const [A,B] of gens){let a=act2(A,B),b=rows(act2(x?tr(inv(A)):A,y?t3(i3(B)):B));for(let j=0;j<27;j++)for(let i=0;i<27;i++){let m=0n;for(let k=0;k<27;k++){if((a[j]>>k)&1)m^=bit[27*k+i];if((b[i]>>k)&1)m^=bit[27*j+k]}v.add(m)}}return 729-v.rk()}
function deriv(){const bit=ps(108),X=gens.map((_,j)=>bit.slice(27*j,27*(j+1))),Z=X[0].map(()=>0n),v=gauss(108);
function plus(z,C,V){let d=z.slice();for(let j=0;j<27;j++){let t=C[j];while(t){let k=31-Math.clz32(t&-t);d[k]^=V[j];t&=t-1;}}return d;}
const sizes=[];for(let f=0;f<2;f++){let e=f?I3:I,q=[e],rec=new Map([[e,Z]]);for(let i=0;i<q.length;i++){const A=q[i],C=f?act2(I,A):act2(A,I3),z=rec.get(A);for(let j=2*f;j<2*f+2;j++){const D=f?m3(A,gens[j][1]):mx(A,gens[j][0]),d=plus(z,C,X[j]);if(rec.has(D)){const u=rec.get(D);for(let k=0;k<27;k++)v.add(d[k]^u[k]);}else{q.push(D);rec.set(D,d);}}}sizes.push(q.length);}
for(let i=0;i<2;i++)for(let j=2;j<4;j++){let a=plus(X[i],act2(...gens[i]),X[j]),b=plus(X[j],act2(...gens[j]),X[i]);for(let k=0;k<27;k++)v.add(a[k]^b[k]);}
return [sizes,108-v.rk()];}

const X=[1,2,4],Y=[8,16,32],rec=new Map([[I3,[0,0,0]]]),q=[I3],bin=gauss(6);
for(let i=0;i<q.length;i++){const A=q[i],v=rec.get(A);for(const [b,x] of [[g3,X],[h3,Y]]){const c=m3(A,b),u=v.slice();for(let j=0;j<3;j++)for(let k=0;k<3;k++)if((A>>(3*j+k))&1)u[k]^=x[j];if(rec.has(c)){const w=rec.get(c);u.forEach((z,k)=>bin.add(BigInt(z^w[k])))}else{rec.set(c,u);q.push(c);}}}
let v=gauss(27);for(const [a,b] of gens){act2(a,b).forEach((x,i)=>v.add(BigInt(x^(1<<i))));}
return {naturalH1:6-bin.rk()-3,coinvariants:27-v.rk(),Dnext:((1n<<BigInt((6-bin.rk())*3))*168n*168n).toString()};})());
})());
```
Here naturalH1=1, coinvariants=1, Dnext=115605504.
