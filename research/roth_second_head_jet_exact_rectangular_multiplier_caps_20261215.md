# Second Roth head jets have an exact two-axis multiplier frontier

Apply the [mixed-head clearing test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0bb0c594c4a0e96132eb0d11e9e1c0e93a355e01/notes/roth-mixed-head-jets-tail-clearance-without-inverting-axes.md) to an explicit two-axis rectangle of ordinary multiplier degrees. This works on the first Witt polynomial graph, not the subsequent terminal multiplier space.

Let p>d≥2, F=x^d−c y^d over F_p with c≠0, q=(p−2)(d−1). Each jet multiplier has x-degree at most A and y-degree at most B. The raw named X-tail target is F^(p−2)F_x^p. Using all head jets of orders 1 and 2, membership holds exactly when
```
(A≥q and B≥0) or (A≥q−1 and B≥1).
```
Using order 2 alone it holds exactly when A≥q and B≥1. Thus for the quintic at p=11, the two minimal rectangles are (36,0) and (35,1), while the exact order-two bank requires (36,1). The Y-tail result exchanges the axes.

## Proof
The [first graph derivative](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116) is a nonzero scalar times x^m, m=p(d−1). Divide out the common F^(p−2) from target and jets. The normalized jet polynomials, up to separate nonzero scalars, are:
```
X  = x^(d−1)(x^d−c y^d)
Y  = y^(d−1)(x^d−c y^d)
XX = x^(d−2)(x^d+(d−1)c y^d)
XY = x^(d−1)y^(d−1)
YY = y^(d−2)((d−1)x^d+c y^d).
```
For example, the exact XX ghost coefficient after reduction and removal of F^(p−2) is binom(d,2)x^(d−2)F−d²x^(2d−2)/2. These are additive head jets, not moving-output compensated jets. By homogeneity we retain only multiplier degree q−1 for X,Y and q for XX,XY,YY. This projection preserves both caps.

Take x^(q−1)X. Its one unwanted term is −c x^(m−d)y^d. Cancel it either with a multiple of x^(q−1)y·XY or by taking a suitable linear combination with x^q·XX: the contamination-to-leading ratios are −c and (d−1)c, distinct since dc≠0. This gives the two rectangles.

For necessity, restriction to y=0 forces A≥q−1; only a pure-x multiplier can contribute and none can have x-degree below q−1. If B=0 and A=q−1, only X,Y are available. The required X contribution has a nonzero y^d term, which Y cannot cancel (its powers are d−1 and 2d−1). For order 2 alone the boundary test forces A≥q, and x^q·XX is repaired by x^(q−1)y·XY. At B=0 no exact-order combination works: for d≥3 the y^d term of XX is unshared by XY, YY, and only XX reaches y^0. For d=2, XX and YY are proportional before multiplication and XY has only y^1, so the y^0 term stays tied to y².

## Accounting and source boundary

Here the unavailable address is the *coefficient of y^d* after the boundary term is produced. A named jet of different order or a multiplier carrying one y can cancel it; the abstract clearing ideal does not show which option was admitted by a two-axis cap. The [Euclidean Smith spectrum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e940640c4de4a31d592719cdb4628d26594ce132/notes/roth-binomial-vertical-smith-euclidean-spectrum.md) measures a different quotient over a donor coefficient field. One useful transfer would be to retain interval-supported multiplier representatives during its monic remainder updates, not infer them from the invariant factors. In the present proof the two needed marks can be read before passing to any quotient by F. The [matched-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/88f6144a29d92174b3dd6bffaa215fea7d9e394d/abstract-concepts/matched-higher-witt-addresses-axis-filtration.md) and [staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) suggest this bookkeeping, but neither proves the [terminal target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md). The rectangle here prices raw multipliers, not the source's discounted total weights or choice of relations. No Lean build or cross-prime transport was verified.

## Replay
Directly expands F^p over the integers for c=1, divides ghost coefficients by p, and compares finite-field ranks. 4,130 rectangles for each bank.

```js
const choose=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
function rank(X,p,N){let basis={};for(let source of X){const v=source.slice();for(let i=0;i<=N;i++){if(!v[i])continue;if(!basis[i]){basis[i]=v;break;}const a=basis[i][i],b=v[i];for(let j=i;j<=N;j++)v[j]=(a*v[j]-b*basis[i][j]+p*p)%p;}}return Object.keys(basis).length}
let checks=0, exactChecks=0;
for(const p of [3,5,7,11,13,17,19,23,29,31])for(let d=2;d<p;d++){
 const q=(p-2)*(d-1),N=p*d-2,P=BigInt(p);
 const row=(i,j,a)=>{let v=Array(N+1).fill(0);for(let k=0;k<=p;k++){
   const x=d*k,y=d*(p-k); if(x<i||y<j)continue;
   let z=choose(p,k)*choose(x,i)*choose(y,j);
   if(z%P!==0n)throw Error('ghost not divisible');
   z=(z/P*((p-k)%2?-1n:1n))%P;
   v[x-i+a]=Number((z+P)%P);
 }return v;};
 const target=Array(N+1).fill(0);
 for(let k=0;k<=p-2;k++){let z=choose(p-2,k)*((p-2-k)%2?-1n:1n); target[p*(d-1)+d*k]=Number((z%P+P)%P);}
 for(let A=Math.max(0,q-3);A<=q+2;A++)for(let B=0;B<=4;B++){
  let X=[], Y=[];for(let j=0;j<=2;j++)for(let i=0;i<=2-j;i++){if(!i&&!j)continue;const s=q+i+j-2;
  for(let a=Math.max(0,s-B);a<=Math.min(s,A);a++){const v=row(i,j,a);X.push(v);if(i+j===2)Y.push(v);}}
  let got=rank(X,p,N)===rank([...X,target],p,N);
  if(got!==(A>=q||(A>=q-1&&B>=1)))throw Error(JSON.stringify({p,d,A,B,got}));
  if((rank(Y,p,N)===rank([...Y,target],p,N))!==(A>=q&&B>=1))throw Error('exact order two');
  checks++;exactChecks++;
 }
}
console.log({checks,exactChecks});
```
