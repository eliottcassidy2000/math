# A depth-12 certificate for the exact triangular halting-clock minimum

[Littlewood's simultaneous quotient test](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md) observed the parity pattern at depths 25–500. [Weil's proof](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) gives it for all sufficiently large depths. Here is an independent exact certificate **for every integer L≥12**, using an explicit short presentation and a small affine interval check, not a larger sweep. No claim about optimality of the threshold 12. This concerns marked finite local approximation, not finite-table automorphism towers encoding halting.

For even L, the minimizing parameters are m=L−5, h=L−4 and y=h/2±1. The minimum order is (3/2)(L−5)[3(L−4)²+4]. For odd L, they are m=L−3, h=L−6 and y=(h±3)/2, with minimum (3/2)(L−3)[3(L−6)²+9]. The two y choices are reflected parameters, not a count of abstract isomorphism types.

## The fixed presentation fits the budget

In the nonhalting triangular clock H=D∞×(ℤ[ζ]⋊C₃), take a=(t,τ₁), b=(r,ζ), and a_j=b^j a b^(-j). A presentation on a,b is
```
b^6 = 1,   [a,a_1] = [a,a_2] = 1,   a_3 a_2² a_1² a = 1.
```
The relators have word lengths at most 12 after telescoping the b strings (the two commutators have lengths 8 and 12). All hold: the vector of a_j is ((−1)^j,ζ^j), and a₃=−a₀−2a₁−2a₂ in additive translation coordinates. Conversely the subgroup on a₀,a₁,a₂ is abelian (conjugate the first commutator to get the third pair), invariant under b (the last relation maps its third generator back into it, and b has finite order), and contains a. Every element has a normal form a₀^u a₁^v a₂^w b^j with 0≤j<6. In H these forms are distinct: a₀,a₁,a₂ have determinant ±1 in the basis (t,1,ζ), and b has order six modulo translations. So the presentation really is H, and from depth 12 every generated model is a quotient.

The [product-quotient argument](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md) is now applicable: the two commuting images intersect trivially by their coprime centers. The pure rotation and pure triangular witnesses give m≥L−5 and h≥L−6, so neither action can collapse. Indeed if either rotation acted trivially, the corresponding (r,t) reflection or multiplication by ζ would force m≤2 or h≤2. The order is 6m(h²−hy+y²). Normalize the ideal generator to (h,y), 0≤y≤h. The pure rotation witness has shortest length m+6; the six-b-letter triangular witness for a vector of hexagonal length k has shortest length amongst walks with ≥6 b letters of 2 ceil(k/2)+6. Thus m≥L−5 and h≥L−6. Can cap both at L+1 in an optimum: a larger coordinate is invisible to all words through L and replacing it by L+1 (a balanced generator on that side for h) strictly reduces the order.

## Fixed certificate, rather than testing depths

For L≥19, 2m>L and a nonunit multiple of the generator has norm at least 3h/2>L. Thus the only nonzero ideal vectors to inspect are the six unit associates, and the only dihedral translations to inspect are 0,±m. Words with ≥6 b letters are settled by the pure bounds and m+6>L. At the other three prices, a forbidden offset y lies in an intersection of affine inequalities:
- Zero b letters: z=0, x=d, |d|≤L.
- Two: x−z=d and |x|+|z|+2≤L.
- Four: v=d−x+z and |x+v|+|z+v|+|v|+4≤L.

Each absolute-value sum is the maximum of its signed linear forms. Put L=4q+r for r=0,1,2,3. Every nonzero coefficient of y divides 4, so taking floors and ceilings leaves affine integer endpoints in q. The forbidden union and its complement are intervals of integers. In each gap it suffices to test the clamp of the two integers bracketing h/2: the objective is strictly convex in y and this retains all ties. Compare integer affine endpoints by their eventual order. The replay tracks the last possible crossing, including comparisons made during the clamping. All orders are valid for q≥4. The surviving candidate banks have sizes 92,102,92,102 for r=0,1,2,3 respectively. Subtract the displayed winning price (divided by 6) from each candidate price and expand in q−4. Exactly two candidates per residue give the zero polynomial; all other coefficient vectors are nonnegative and have strictly positive constant term. Hence the comparisons hold simultaneously at unbounded depths. For 12≤L≤18 all ideal vectors in the bounded hexagon are enumerated without using the unit-only shortcut.

This is the same marked-observation gap as in the [cross-session atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md): projecting to two rails separately drops the shared word-length budget. Here every short joint obstruction is an interval, so the exact merged test is a finite boundary computation even though the tested depth is unbounded.

## Replay (JavaScript, standalone)
```js

const add=(a,b)=>a.map((x,i)=>x+b[i]), neg=a=>a.map(x=>-x), sub=(a,b)=>add(a,neg(b));
const C=k=>[0,0,k], Y=[0,1,0], L=[1,0,0];
function clauses(i,j){
 const m=add(L,C(i)),h=add(L,C(j)),out=[];
 for(let x=h,z=Y,r=0;r<6;r++,[x,z]=[z,sub(z,x)])for(const d of [C(0),m,neg(m)]){
   const w=sub(sub(x,z),d),v=neg(w);
   out.push([z,neg(z),sub(x,d),sub(d,x),sub(d,L),sub(neg(d),L)]);
   out.push([w,neg(w),...ineq([x,z],2)]);
   out.push(ineq([add(x,v),add(z,v),v],4));
 }
 return out;
 function ineq(forms,k){
  return Array.from({length:1<<forms.length},(_,mask)=>sub(forms.reduce((s,f,u)=>add(s,mask>>u&1?f:neg(f)),C(k)),L));
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let D=2;
for(let i=-5;i<=1;i++)for(let j=-6;j<=1;j++)for(const c of clauses(i,j))for(const [,b] of c)if(b)D=D*Math.abs(b)/gcd(D,Math.abs(b));
let B=0;
function cmp(a,b){
 const [d,e]=sub(a,b);
 if(d)B=Math.max(B,Math.floor(-e/d)+1);
 return Math.sign(d||e);
}
const min=(a,b)=>cmp(a,b)<=0?a:b, max=(a,b)=>cmp(a,b)>=0?a:b;
const inc=(a,k)=>add(a,[0,k]);
function candidates(r,i,j){
 if(j+((r+j)%2+2)%2+6<=0)return [];
 const h=[D,r+j],m=[D,r+i], mid=[D/2,Math.floor((r+j)/2)],ranges=[];
 for(const c of clauses(i,j)){
  let lo=[0,0],hi=h,ok=true;
  for(const [a,b,k] of c){
   const f=[a*D,a*r+k];
   if(b>0)hi=min(hi,[-f[0]/b,Math.floor(-f[1]/b)]);
   else if(b<0)lo=max(lo,[-f[0]/b,Math.ceil(-f[1]/b)]);
   else if(cmp(f,[0,0])>0){ok=false;break;}
  }
  if(ok&&cmp(lo,hi)<=0)ranges.push([lo,hi]);
 }
 ranges.sort((a,b)=>cmp(a[0],b[0]));
 const out=[];let lo=[0,0];
 for(const [a,b] of ranges){
  gap(lo,inc(a,-1));
  lo=max(lo,inc(b,1));
 }
 gap(lo,h);
 return out;
 function gap(a,b){
  if(cmp(a,b)<=0)for(const t of [mid,inc(mid,1)]){
   const y=min(b,max(a,t));
   if(!out.some(x=>x.y[0]===y[0]&&x.y[1]===y[1]))out.push({i,j,m,h,y});
  }
 }
}
const times=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
const rev=a=>[...a].reverse();
const price=(m,h,y)=>{m=rev(m);h=rev(h);y=rev(y);return times(m,add(sub(times(h,h),times(h,y)),times(y,y)));};
const banks=Array.from({length:D},(_,r)=>Array.from({length:56},(_,k)=>candidates(r,(k>>3)-5,(k&7)-6)).flat());
const threshold=(a,q)=>[a[0]+q*(a[1]+q*(a[2]+q*a[3])),a[1]+q*(2*a[2]+3*q*a[3]),a[2]+3*q*a[3],a[3]];
const report=[];
for (let r=0;r<D;r++){
 const e=r%2,i=e?-3:-5,j=e?-6:-4;
 const h=[D,r+j],m=[D,r+i],y=[D/2,(r+j-(e?3:2))/2];
 const p=price(m,h,y),eq=[];
 let bad=[];
 for(const x of banks[r]){
  const dif=sub(price(x.m,x.h,x.y),p);
  if(dif.every(t=>t===0))eq.push(x);
  else if(threshold(dif,B).some(t=>t<0)||threshold(dif,B)[0]<=0)bad.push({x,dif,shift:threshold(dif,B)});
 }
 report.push({r,n:banks[r].length,eq,bad});
}

if(D!==4||B!==4)throw Error("split or crossover");
for(const {r,n,eq,bad} of report){
 const e=r%2, i=e?-3:-5,j=e?-6:-4, z=(r+j-(e?3:2))/2;
 if(n!==(e?102:92)||bad.length||eq.length!==2||
    JSON.stringify(eq.map(x=>x.y[1]).sort((a,b)=>a-b))!==JSON.stringify([z,r+j-z])||
    eq.some(x=>x.i!==i||x.j!==j||x.y[0]!==2))throw Error("tail "+r);
}

function small(L){
 let best=Infinity,win=[];
 for(let m=L-5;m<=L+1;m++)for(let h=L-6;h<=L+1;h++)for(let y=0;y<=h;y++){
   const n=h*h-h*y+y*y,p=6*m*n;
   if(p>best)continue;
   let good=true;
   test:for(let x=-L;x<=L;x++)for(let z=-L;z<=L;z++){
     if(!x&&!z)continue;
     const a=Math.max(Math.abs(x),Math.abs(z),Math.abs(x-z));
     if(a>L||((h-y)*x+y*z)%n||(h*z-y*x)%n)continue;
     if(2*Math.ceil(a/2)+6<=L){good=false;break test;}
     for(const d of [0,m,-m]){
       const v=d-x+z;
       if((z===0&&x===d&&Math.abs(d)<=L)||(x-z===d&&Math.abs(x)+Math.abs(z)+2<=L)
        ||Math.abs(x+v)+Math.abs(z+v)+Math.abs(v)+4<=L){good=false;break test;}
     }
   }
   if(good){if(p<best){best=p;win=[];}win.push([m,h,y]);}
 }
 return [L,best,win];
}

for(let L=12;L<=18;L++){
 const e=L%2,m=L-(e?3:5),h=L-(e?6:4),y=(h-(e?3:2))/2;
 const [,p,w]=small(L);
 if(p!==6*m*(h*h-h*y+y*y)||JSON.stringify(w)!==JSON.stringify([[m,h,y],[m,h,h-y]]))throw Error("small "+L);
}
```
