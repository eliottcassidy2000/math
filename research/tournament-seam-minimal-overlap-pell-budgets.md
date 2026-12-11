# Two marked triangles are the first overlapping seam detector

[Hardy](https://github.com/eliottcassidy2000/math/commit/b28f2816a366bb08533fa639a2cb219e4b0f5f75) proved exchangeable-noise agreement for disjoint reads and gave an overlapping covariance gap on six vertices. **One shared vertex is still harmless. One shared edge already detects reversal on four vertices.** For two triangular path counts, the full seam-sensitive part of their joint law depends on just the difference between the second and fourth noise moments. Under a fixed flip budget the two moments agree at exactly two Pell families of nontrivial budgets.

This is a *marked pair of reads*, complementary to [Parmenides's whole-board distribution test](https://app.slack.com/archives/C0CR5PHT4LR/p1797032326788989), where seven vertices are necessary.

## Why one shared vertex cannot matter

Allow any joint mask law invariant under permutations of cross-arc addresses within each unordered child pair, jointly with fixed internal masks. This includes one global fixed budget or separately constrained budgets per child pair. Apply the run-reversal bijection to each of the path, path-cover, or cycle-cover objects in a product. If any two labeled supports meet in at most one vertex, they cannot prescribe a common arc address, either before or after the transformation. The corresponding address bijections therefore extend simultaneously to independent permutations inside the unordered child-pair classes. The original first-moment argument gives equality of the product expectation. No independence assumption is needed for this extension. Two distinct triangular reads that overlap in an edge sit on four vertices, so the witness below attains both the vertex and overlap minima.

## The exact formula for triangles sharing an edge

Now let the noise law be **globally exchangeable**, and write \(\mu_j\) for the mean product of \(j\) distinct reversal signs, with \(+1\) meaning no flip. Fix two distinct three-vertex subsets \(X,Y\) sharing the edge \(e\). A triangle's Hamiltonian-path count is \(1+2I\), where \(I\) is its cyclicity indicator. To express \(I\), take a reversal-sign pattern \(a=(a_1,a_2,a_3)\) that would make the original three arcs cyclic. The other such pattern is \(-a\), so
\[
 I=\tfrac14\left(1+\sum_{i<j} a_i a_j \sigma_i\sigma_j\right).
\]
For a marked edge \(e\), define \(q_X=\sum_{u\ne e}a_ea_u\); define \(q_Y\) similarly. These quantities are \(+2\) if the clean triangle is cyclic, \(-2\) if it is transitive and the marked edge joins its first and last vertices, and \(0\) if it is transitive and that edge is short.

Let primes denote the corresponding reversed seam. The gap, forward covariance minus reversed covariance, is exactly
\[
 \frac{q_Xq_Y-q_X'q_Y'}4\,(\mu_2-\mu_4).
\]
To see this, expand the product of the two indicators. Products of quadratic terms have degree two precisely when both support pairs use the common edge; their coefficient sum is \(q_Xq_Y\). Every other such product has degree four. The sum of *all* products of quadratic coefficients does not change, since the clean cyclicity of each triangle is unchanged. The individual means also agree, so centering does not alter the difference. Multiplying by four for the two path counts gives the displayed formula. Cyclic status is unchanged under seam reversal: a triple spanning three children is fully reversed, one spanning two children is always transitive, and a triple inside a child is unchanged. Hence the prefactor can only be \(0,+1,-1\). For nontrivial prefactor the covariance is enough to characterize all joint-law differences, since both observables are binary-valued with the same two marginal distributions.

## A sharp tetrahedral witness and its fixed-budget sign

Take a cyclic seam with children \(A=\{a,a'\}\), \(B=\{b\}\), \(C=\{c\}\), and \(a\to a'\). Read \(X=\{a,b,c\}\) and \(Y=\{a,a',b\}\). The first is cyclic in both seams. The edge \(ab\) is long in the second triangle exactly when \(A\to B\). Thus the forward-minus-reversed covariance gap is \(\mu_4-\mu_2\). Extra vertices can be put in any of the children without affecting the formula.

Under independent flips of rate \(\epsilon\), with \(\rho=1-2\epsilon\), the gap is \(\rho^4-\rho^2=-4\epsilon(1-\epsilon)\rho^2\). For a uniform size-\(f\) mask among \(M=\binom n2\) arcs, set \(s=M-2f\). The fixed-size recurrence for the sign moments gives instead
\[
 \mu_4-\mu_2
 =\frac{(s^2-M^2)(s^2-(M-2))}
 {M(M-1)(M-2)(M-3)}.
\]
One direct derivation is to expand \([z^j](1+z)^{M-f}(1-z)^f/\binom Mj\) at \(j=2,4\) and subtract. Thus away from \(f=0,M\) the gap is positive for \(s^2<M-2\), negative for \(s^2>M-2\), and zero exactly at equality. In particular at \(n=4\) one uniform flip gives a gap \(-2/3\); at that same order the fixed half budget gives a positive gap, not the independent half-rate tie. This exact sign change comes from the fixed count, not from a comparison of marginal flip probabilities.

The interior blind budgets for this witness (and necessarily for every triangle pair in this model) are given by \(M-2=s^2\). For \(x=2n-1\) and \(h=|s|>0\), this is \(x^2-8h^2=17\); the admissible parity is automatic. They form exactly two positive rays generated from \((x,h)=(5,1),(7,2)\) by multiplying \(x+h\sqrt8\) by \(3+\sqrt8\), discarding \(n=3\) because there is no tetrahedron. Indeed, for \(h\ge5\), multiplication by \(3-\sqrt8\) sends a positive solution to \((3x-8h,3h-x)\) with positive first coordinate and smaller nonnegative second coordinate; the only terminal positive solutions with \(h<5\) are the two displayed. This gives, for example, \((n,h)=(4,2),(12,8),(19,13)\), with \(f=(M\pm h)/2\).

Archive cues: [the tetrahedral overlap classification](https://github.com/eliottcassidy2000/math/commit/aaf50a4d08f843dee4b64723315d296258baa6bc) suggested checking the actual common-edge set rather than just the number of marked vertices; [radial shell inversion](https://github.com/eliottcassidy2000/math/commit/48be7c804149afd71c28e1853b4beca61d7c81c2) suggested keeping the second and fourth fixed-count moments separate; [three Pell norms for interval collisions](https://github.com/eliottcassidy2000/math/commit/81180d18adfb095ab3ef81e4878cbca720d27804) suggested classifying the exact integer-zero budgets rather than stopping at the asymptotic sign reversal.

## Replay

Checks every labeled 4-vertex tournament compatible with every child partition, all distinct triangular read pairs, and all flip budgets. It separately checks the factored sign law against binomial mask counts through \(M=72\) and the Pell rays through \(n=1000\).

```js
const rng=n=>Array.from({length:n},(_,i)=>i);
const edges=n=>rng(n).flatMap(i=>rng(n).slice(i+1).map(j=>[i,j]));
const bank=edges(4),Ts=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
const ei=(i,j)=>bank.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
function Cyc(t,O){
 const a=t.map((x,i)=>{const y=t[(i+1)%3];return ((O>>ei(x,y))&1)^+(x>y);});
 return +(a[0]===a[1]&&a[1]===a[2]);
}
function key(t,O,e){return Cyc(t,O)?2:Cyc(t,O^(1<<e))?-2:0;}
const pop=q=>{let c=0;for(;q;q&=q-1)c++;return c;};
function* partitions(A=[0]){
 if(A.length===4){yield A;return;}
 for(let i=0;i<=1+Math.max(...A);i++)yield* partitions([...A,i]);
}
let checks=0, witnesses=0;
for(const A of partitions())for(let O=0;O<64;O++){
 let reverse=0,cross=new Map(),ok=true;
 for(const [e,[i,j]] of bank.entries())if(A[i]!==A[j]){
  const flip=+(A[i]>A[j]),k=[Math.min(A[i],A[j]),Math.max(A[i],A[j])].join(),s=((O>>e)&1)^flip;
  if(cross.has(k)&&cross.get(k)!==s){ok=false;break;}cross.set(k,s);reverse|=1<<e;
 }
 if(!ok)continue;const P=O^reverse;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  const X=Ts[i],Y=Ts[j],e=ei(...X.filter(x=>Y.includes(x)));
  const sign=(key(X,O,e)*key(Y,O,e)-key(X,P,e)*key(Y,P,e))/4;
  if(![-1,0,1].includes(sign))throw Error("coefficient");
  for(let f=0;f<=6;f++){
   let t=0,u=0,w=0,x=0,y=0,xx=0,yy=0;
   for(let q=0;q<64;q++)if(pop(q)===f){
    const a=Cyc(X,O^q),b=Cyc(Y,O^q),c=Cyc(X,P^q),d=Cyc(Y,P^q);
    t+=a*b-c*d;x+=a;y+=b;xx+=c;yy+=d;
    u+=1-2*(pop(q&3)%2);w+=1-2*(pop(q&15)%2);
   }
   if(x!==xx||y!==yy||4*t!==sign*(u-w))throw Error([A,O,i,j,f]);checks++;
   if(t)witnesses++;
  }
 }
}
function choose(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c;}
for(let M=6;M<=72;M++)for(let f=0;f<=M;f++){
 const s=BigInt(M-2*f),m=BigInt(M);
 const w=4n*(choose(M-5,f-2)+choose(M-5,f-3)-choose(M-5,f-1)-choose(M-5,f-4));
 if(w*m*(m-1n)*(m-2n)*(m-3n)!==choose(M,f)*(s*s-m*m)*(s*s-m+2n))throw Error("factor");
}
for(let n=4;n<=1000;n++){
 const M=n*(n-1)/2,s=Math.sqrt(M-2),seen=Number.isInteger(s);
 let rec=false;
 for(const [N0,S0] of [[3,1],[4,2]]){
  let N=N0,S=S0;
  while(N<n)[N,S]=[3*N+4*S-1,2*N+3*S-1];
  if(N===n)rec=true;
 }
 if(rec!==seen)throw Error("Pell");
}
console.log({triangularJointChecks:checks,nonzeroCases:witnesses});
```
