# Integral readers cannot cross exactly two coalescing Pollock outer levels

This closes the both-integral branch left by [Euler's nonintegral degree bill](https://app.slack.com/archives/C0CR5PHT4LR/p1797032640039039). The statement is local to the aligned degree-27 opposite-composition model. Assume monic integral inner/outer polynomials \(u,w\) of degrees 9,3; distinct actual outer roots; unramified splitting data; exactly two distinct reduced outer values; two readers \(k_1,k_2\in\mathbb Z_3[X]\) of degree at most 13 taking all nine exact label pairs once in each true \(u\)-fiber. The label reductions are the simple roots of \(L_1=X^3-X^2-1\) and \(L_2=X^3-X^2-2\), as in [Gauss's setup](./gauss_pollock_degree27_good_reduction_two_denominator_digits_excluded_20261211.md). These assumptions are incompatible, even without requiring degree at most 11 for the difference of the reads.

## Why the collision determines the reads on the whole residue ring

Let \(R=\bar u-a\) be the repeated level and \(S=\bar u-b\) the simple one. Both \(a,b\in\mathbb F_3\), and \(S=R+c\) with \(c\in\{1,2\}\). Within each true fiber, the nine reductions are distinct: integral readers on two points having equal reduction would read the same pair mod 3, hence the same exact pair. So \(R,S\) are squarefree.

Both have factor degrees \(3+6\). Every residue's degree is a multiple of 3 since \(L_2\) is irreducible. At least one residue has degree divisible by 2 as \(L_1\)'s quadratic labels occur. The only such partition of nine is \(3+6\). This avoids needing to split into rational and conjugate actual outer values. At the sextic factor the \(L_1\) label cannot be rational, as the cubic factor reads only the rational label and the whole fiber sees all three.

At each root \(r\) of \(R\) there is one root in each of the two true fibers, \(t\ne s\), with the same reduction and the same exact two labels. Reducing the divided difference \((k_j(t)-k_j(s))/(t-s)=0\) gives \(\bar k_j'(r)=0\), for both \(j\). Put \(h_j\) equal to the unique degree-\(<9\) representative of the cube root of \(\bar k_j\bmod R\) in the finite product of fields \(\mathbb F_3[X]/R\). Its values are still roots of \(L_j\), since inverse Frobenius permutes those labels. Now \(\bar k_j-h_j^3\) and its derivative vanish at every \(r\), so
\[
             \bar k_j = \operatorname{rem}_{R^2}(h_j^3).
\]
The equality holds as polynomials, not just on the roots, because \(\deg \bar k_j\le 13<18\). Conceptually, the repeated fiber does not just check labels: it prescribes their first derivatives. The local value and derivative data are the order-two case of [finite-field multiplicity interpolation](https://www.ias.edu/sites/default/files/math/csdm/10-11/skopparty_high_rate_codes_2ith_sublinear_time_decoding.pdf#page=5); the identity here follows directly by cubing.

## Exact finite exclusion

There are eight monic irreducible cubics and 116 monic irreducible sextics over \(\mathbb F_3\). Pair them to get \(R\), and inspect both shifts for an \(S\) of type \(3+6\): there are 50 ordered pairs. In the cubic and sextic factor fields, the two readers have respectively \(1\times2\) and \(3\times3\) candidate assignments for \(h_j\) at \(R\)'s factors (the rational \(L_1\) label is forbidden on the sextic). Glue each pair by CRT, cube, and take the remainder mod \(R^2\). The degree cap leaves respectively 10 and 24 candidates across the 50 pairs; eight repeated rings have candidates for both charts. But **neither reader passes the simple-fiber test even separately**. The code performs polynomial arithmetic only over \(\mathbb F_3\); all factor and label lists are generated, not supplied.

~~~js

function census(){
const m=x=>(x%3+3)%3, clean=a=>{while(a.length&&!a.at(-1))a.pop();return a};
const plus=(a,b,s=1)=>clean(Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]||0)+s*(b[i]||0))));
const mul=(a,b)=>{const c=Array(a.length+b.length).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return clean(c.map(m))};
const rem=(a,b)=>{a=a.slice();while(a.length>=b.length){const d=a.length-b.length,v=a.at(-1)*b.at(-1);for(let i=0;i<b.length;i++)a[i+d]=m(a[i+d]-v*b[i]);clean(a)}return a};
const vec=(i,n)=>clean(Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3));
const list=Array.from({length:7},(_,n)=>Array.from({length:3**n},(_,i)=>{let f=vec(i,n);f.length=n;return [...Array.from(f,x=>x||0),1]}));
const irr=n=>list[n].filter(f=>list.slice(1,1+Math.floor(n/2)).flat().every(g=>rem(f,g).length));
const D=irr(3),E=irr(6), key=a=>a.join(''), DP=new Set(D.map(key)),EP=new Set(E.map(key));
const exact=(a,b)=>{let c=[],t=a.slice();while(t.length>=b.length){let d=t.length-b.length,v=t.at(-1);c[d]=v;t=plus(t,[...Array(d).fill(0),...b],-v)}return t.length?null:Array.from(c,x=>x||0)};
const root=(h,f,c)=>!rem(plus(plus(mul(mul(h,h),h),mul(h,h),-1),[c],-1),f).length;
const maps=new Map();
for(let f of [...D,...E]){
 let A=[[],[]];for(let z=0;z<3**(f.length-1);z++){const h=vec(z,f.length-1);for(let j=0;j<2;j++)if(root(h,f,j+1))A[j].push(h)}
 maps.set(key(f),A);
}
const cube=a=>{const c=Array(3*a.length).fill(0);a.forEach((v,i)=>c[3*i]=v);return clean(c)};
const inv=(a,d)=>{for(let i=1;i<27;i++){const t=vec(i,3);if(key(rem(mul(a,t),d))==='1')return t}throw 0};
let stat=[D.length,E.length,0,0,0,0,0,0,0], rows=[];
for(let d of D)for(let e of E){
 const R=mul(d,e), R2=mul(R,R);let mates=[];
 for(let c of [1,2]){
  const S=plus(R,[c]);
  for(let ds of D){const es=exact(S,ds);if(es&&EP.has(key(es)))mates.push([ds,es]);}
 }
 if(!mates.length)continue;
 stat[2]++;
 const b=inv(rem(e,d),d);
 let caps=[[],[]];
 for(let j=0;j<2;j++){
  const U=maps.get(key(d))[j],V=maps.get(key(e))[j].filter(f=>j!==0||f.length>1);
  for(let u of U)for(let v of V){
   const h=plus(v,mul(e,rem(mul(plus(u,v,-1),b),d)));
   const k=rem(cube(h),R2);
   if(k.length<=14)caps[j].push(k);
  }
 }
 stat[3]+=caps[0].length;stat[4]+=caps[1].length;
 if(caps[0].length&&caps[1].length)stat[5]++;
 for(let [ds,es] of mates){
  stat[6]++;
  const p=caps.map((bank,j)=>bank.filter(f=>root(f,ds,j+1)&&root(f,es,j+1)&&(j!==0||rem(f,es).length>1)));
  stat[7]+=p[0].length;stat[8]+=p[1].length;
  for(let f of p[0])for(let g of p[1])rows.push([d,e,ds,es,f,g,plus(f,g,-1).length-1]);
 }
}
return {stat,rows};
}

const {stat,rows}=census();
if(JSON.stringify(stat)!=='[8,116,50,10,24,8,50,0,0]' || rows.length) throw Error(JSON.stringify({stat,rows}));
console.log(stat);
~~~

This eliminates the last integral case of the double-collision branch. The three-coalescing case needs a different test: there is no disjoint translated level (S) left to verify. Outside the aligned degree-27 chart this gives no obstruction to Pollock representations.
