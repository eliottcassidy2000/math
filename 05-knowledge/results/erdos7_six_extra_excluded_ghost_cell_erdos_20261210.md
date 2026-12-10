# Erdős #7: the six-extra shallow leaf is impossible

**Proved.** In a hypothetical finite distinct odd covering system with \(v_3(\operatorname{lcm})\le2\), every live ternary leaf needs **at least seven extra labels**. In particular the [unique six-extra chart](erdos7_unique_six_extra_leaf_pattern_erdos_20261210.md) is impossible. This is a conditional branch exclusion, not a solution to unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7), nor an exclusion of covers at depth at most two whose live leaves all have more extras.

## 1. A smaller reference that still admits both compressions

Use the five surviving first-digit cells and the [forced deeper placements](erdos7_five_cell_joint_distortion_erdos_20261210.md). There is a long row of four cells, a short row of one, and the short cell lies in the double column. The mod-25 and mod-125 pure classes are disjoint and in the long row. The mod-49 pure class is in the double column. Use suffix coordinates, so cells with different first digits can be compared by identifying their suffix digit sequences.

Write \(A\) for the portion of the long row's 5-adic suffix surviving 25 and 125, of absolute mass \(19/125\). Let \(B\) be the portion of the double column's 7-adic suffix surviving 49, of absolute mass \(6/49\), and \(D\) the excluded subcell, of mass \(1/49\). The reference after removing these three pure classes would use \(A\times B\) in the long/double cell. Instead enlarge just that cell to
\[
   (\text{full row}\times B)\ \cup\ (A\times\text{full column}),
\]
two disjoint rectangles if written as \((\text{full row}\times B)\sqcup(A\times D)\). Keep the three long single cells at \(A\times\text{full column}\), and the short cell at \(\text{full row}\times B\). The reference mass is
\[
 H=3(19/125)(1/7)+2(1/5)(6/49)+(19/125)(1/49)=718/6125 .
\]
The added portions are already smoothly covered; the actual smooth survivor is contained in this reference. By [the early smooth slack identity](erdos7_six_extra_remaining_grid_slack_125_625_343_20261210.md), that survivor has absolute Haar mass at least \(13/140\). In particular no gain in the smooth floor is assumed from the extra reference geometry.

## 2. Convex concentration with the two small enlargements

Use the [five-cell distortion proof](erdos7_five_cell_joint_distortion_erdos_20261210.md), integrating out previously distorted late coordinates in reverse order by the [conditional comonotone comparison](https://arxiv.org/html/2611.15110v1#S2.SS2). Its hypothesis for a late prime \(p\) only uses the preserved early reference law and the conditional caps on already distorted primes. After that step, every earlier-axis tag contributes a nonnegative coefficient times its indicator. We upper-bound the hinge on their sum.

At each move below fix all digit coordinates other than the digit being moved, and fix the independent late comparison variables. Each admitted digit has the same unnormalized counting weight. If the target digit is admitted whenever some source is admitted, moving every digit-specific contribution to the target can only increase the sum of the increasing convex hinge. Indeed the wildcard part is the same at all admitted digits; \(\Phi(A+x)+\Phi(A+y)\le\Phi(A+x+y)+\Phi(A)\) merges admitted contributions, and moving a previously unadmitted contribution adds a nonnegative term. The omitted suffix digits are preserved when moving a tag.

* **First 5-digit.** Move all 5-specific tags to the long row. Its double cell contains a copy of the short cell with precisely the same suffix coordinates, and the other columns have no short cell.
* **First 7-digit.** Move all 7-specific tags to the double column. Its long cell contains a suffix-preserving copy of each of the three long single cells. The short row already has only the double cell.
* **Remaining 5-digits.** For the second digit choose a pristine mod-25 branch of \(A\), avoiding the mod-25 class and the mod-25 parent of mod 125. Such a branch exists since only two of five digits are forbidden by this choice. In every long cell and for every relevant 7-adic suffix that branch has all its suffixes admitted. Move all depth-\(\ge2\) 5-tags there, and concentrate all further digits on one suffix. There are no 5-specific tags left on the short row.
* **Remaining 7-digits.** Choose any of the six admitted second digits in \(B\). In the double column, it admits all 5 suffixes wherever another candidate is admitted: even on the long cell the exceptional digit \(D\) admits only \(A\). Move all depth-\(\ge2\) 7-tags to this branch and concentrate deeper digits there. No 7-specific tag is left in a single column.

These moves work on the enlarged reference, not on the actual smooth survivor. In particular, moving first digits after cutting out both pure axes without enlarging the double/long cell would not justify the comparison.

## 3. Exact scalar calculation

After these moves, let \(E_5,E_7\) be the matching prefix depths. The following four product components have weights given in units of \(1/718\):

| Weight | 5-depth | 7-depth |
|---:|---|---|
| 399 | restricted positive on \(A\) | 0 |
| 150 | full positive | restricted positive on \(B\) |
| 19 | restricted positive on \(A\) | 1 |
| 150 | 0 | restricted positive on \(B\) |

“Full positive” has \(\Pr(E=e)=(p-1)/p^e\) for \(e\ge1\). “Restricted positive” has \(\Pr(E\ge1)=1\) and \(\Pr(E\ge e)=p^{-e}/\gamma\) for \(e\ge2\), with \((p,\gamma)=(5,19/125)\) or \((7,6/49)\). For example, in the weight-19 piece the second digit at 7 is the excluded digit \(D\), so no concentrated 7-tag of depth two or higher can match there. The initial divisor count is \((1+E_5)(1+E_7)\); as in the five-cell calculation, earlier distorted primes independently multiply it by \(1+E_p\) with \(\Pr(E_p\ge e)=1/((1-\delta_p)p^e)\).

The exact integer recursion below gives a late-primary bound of \(0.778797186138695440341766\) on the enlarged reference, including the prime tail. In absolute Haar units this is below \(0.091295\), while \(13/140>0.092857\). The restriction to one primary per **original** late cofactor is valid here: all six extra labels were at \(5,7,35\). A cover would have to cover the smooth survivor under the distorted law, whose early marginal has not changed, so this is a contradiction.

The replay uses the unchanged thresholds and tail proof from [the five-cell comparison](erdos7_five_cell_joint_distortion_erdos_20261210.md) and [Dai–Li–Li–Yi, Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2.SS3). It changes the initial law and its first and third moments, retaining downward probability and upward moment rounding. A geometric variable \(G\) with \(\Pr(G=j)=(1-1/p)p^{-j}\) has its first three moments \(1/(p-1),(p+1)/(p-1)^2,(p^2+4p+1)/(p-1)^3\); these give the stated new initialization. The final assertion is a strict integer comparison with \(13/140\), not a numerical extrapolation.

```js
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p)=>p===5n?[125n,19n]:[49n,6n]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const mix=[[399n,2,0],[150n,1,2],[19n,2,3],[150n,0,2]];
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],718n*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(718n*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}
for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail};}


const q=replay(table,300,280);
if (718n*140n*q.all>=13n*6125n*q.W) throw Error("does not close six-extra");
console.log(String(q.T),String(q.tail),String(q.all),String(q.W));

```
