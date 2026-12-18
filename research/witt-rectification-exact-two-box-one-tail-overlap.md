# The exact two-box overlap under first-tail rectification

This sharpens the [bounding rectangle](https://github.com/eliottcassidy2000/math/blob/a06296c7f63da3cb1cd3146202b4acfaea7bb42a/research/heraclitus-witt-rectification-sharp-rectangular-budget-transport.md) by keeping *both* the original and the target box on the same polynomial. Work in weight D with heads x,y of weight one and tails A,B of weight p. Use only the heads and terms linear in A or B. The shift is A↦A+F(x,y), B↦B+F(y,x), where F is homogeneous of weight p and d is its largest y-exponent. It can be the genuine equivariant shift, for which d=2 floor((p+1)/6); the proof works for any such F. No vanishing gates are additionally imposed here.

Let I,J be the allowed original and target intervals of first-slot weights, intersected with [0,D]. For example the caps (M,N) give I=[D−N,M] clipped to [0,D]. If I and J do not meet, the overlap is zero. Otherwise let K=I∩J=[L,U] and let their union be [l,u]. The head, A-tail and B-tail contributions to the exact overlap dimension are the lengths of
```
[L,U],   [max(L,p,l+d),U],   [L,min(U,D−p,u−d)],
```
respectively, with reversed intervals counted as empty.

## Proof and lifts

The coefficients of A and B do not change, so their first-slot weights must lie in K. A monomial using A has first-slot weight r≥p; its head correction goes from r to r−j, where j runs through the y-exponents in F. B instead takes r to r+j and has r≤D−p. Thus the A correction can only leak to the left of J, and the B correction only to its right. Contributions inside J are already legal. Contributions inside I outside J can be canceled using an original head polynomial. Only leakage outside the union [l,u] is forbidden.

The least x-power of a product of two homogeneous binary forms is the sum of their least powers, and likewise for greatest powers. Therefore no combination of A terms can avoid the forbidden left boundary unless its smallest occupied first-slot weight r satisfies r−d≥l. The B condition is similarly r+d≤u for its largest occupied first-slot weight. The extrema cannot be canceled against each other because their forbidden ranges are disjoint. Once these inequalities hold, there is a unique required head correction on I outside J: the negative of the spill there. The arbitrary head supported in K gives the first interval and completes the lift. This argument is characteristic-independent and does not discard the named source/target axes.

For p=5, d=2, weight 12, original caps (9,8) and target caps (10,7), this gives 5+4+3=12 directions. The input alone admits 15. At identical source and target boxes this erosion of the two opposing tails is exact; the head is untouched.

## Replay

The test uses nonzero extremal coefficients and dense intermediate coefficients, and compares exact finite-field elimination against the three lengths. The proof shows that the intermediate coefficients do not affect the result.
```js
function run(p,d){
const mod=x=>(x%p+p)%p;let count=0;
for(let D=0;D<=3*p;D++)for(let l=0;l<=D;l++)for(let u=l;u<=D;u++){
for(let q=0;q<9;q++){
 const ll=(13*q+7*l+u)%(D+1),uu=ll+(q*q+5*u+3*l)%(D+1-ll);
 const I=[l,u],J=[ll,uu],L=Math.max(l,ll),U=Math.min(u,uu),lo=Math.min(l,ll),hi=Math.max(u,uu);
 const len=(a,b)=>Math.max(0,b-a+1);const expected=len(L,U)+len(Math.max(L,p,lo+d),U)+len(L,Math.min(U,D-p,hi-d));
 const P=new Map;let n=0;
 for(let f=0;f<3;f++)for(let r=l;r<=u;r++){
   if(f===1&&r<p||f===2&&r>D-p)continue;n++;
   const v=new Map;
   const put=(z,y)=>{y=mod((v.get(z)||0)+y);if(y)v.set(z,y);else v.delete(z);};
   const bad=r=>r<ll||r>uu;
   if(bad(r))put(f*(D+1)+r,1);
   if(f) for(let j=0;j<=d;j++){const rr=r+(f===1?-j:j);if(bad(rr))put(rr,(j+1)%p);}
   while(v.size){const k=Math.min(...v.keys()),c=v.get(k),old=P.get(k);
     if(!old){P.set(k,v);break;}
     let inv=1;while(mod(inv*old.get(k))!==1)inv++;
     for(const[t,b]of old)put(t,-c*inv*b);
   }
 }
 if(n-P.size!==expected)throw Error([p,d,D,I,J,n-P.size,expected]);count++;
}
}return count;}
console.log([run(5,2), run(7,2), run(11,4)]); // 7344, 18216, 64260
```
