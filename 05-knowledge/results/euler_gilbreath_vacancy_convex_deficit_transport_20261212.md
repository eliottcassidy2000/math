# Convex deficit transport excludes 621 rectangles at five vacancy factors

Starting from the [marked 55-cover seed and one-slope transport](https://github.com/eliottcassidy2000/math/commit/b5b14b6ded30c348a78c96d9319359e41b444fd9), keeping *all exposed slopes* of the deficit bound gives
```
R_4>=185, R_5>=622, R_6>=2079, R_7>=6933, R_8>=23114.
```
In particular this excludes 621 at five factors. For eight and higher it also gives a slight improvement over iterating unweighted slicing from 2079; by nine factors, the surviving lower bounds need only unweighted slicing.

Write n for cover size, D for total rectangle area deficit summed over the t axes, and d=D/t. As in the marked proof, a valid bound n+beta*d>=B at t axes, beta>=0, transports to n+(beta−1/9)*d>=10B/3 at t+1 axes. Also d<=9n−30R_previous. Important: a negative output slope is still a constraint at that level, although it is not transported as an input slope. The integrality is on D, not on d.

At four factors the seed yields the lower envelope represented by (n,D)=(185,48),(186,20),(187,0). The previously used slope beta=1/5 supports the last two points. Their other neighbor has a distinct supporting slope:
```
n+d/7 >= 1307/7.
```
Transporting that slope gives n+2d/63 >= 13070/21 at five factors. At n=621, the ordinary slice bound gives d<=9*621−30*185=39, and even this maximum violates the transported inequality. Thus n>=622. This uses the same combinatorial seed but a different exposed face.

For completeness, carry every valid supporting slope. At each stage t, for each candidate n keep the smallest integer D allowed by all lower inequalities and reject it if it exceeds any upper inequality. Stop at the first n for which D=0 is possible, since larger n and nonnegative D give no stronger lower bound at positive slope. Then retain all supporting slopes of the finite lower hull and apply the transport. The resulting necessary envelopes (they do not certify existence) are
```
3: (55,12), (56,0)
4: (185,48), (186,20), (187,0)
5: (622,75), (623,19), (624,0)
6: (2079,40), (2080,0)
7: (6933,60), (6934,0)
8: (23114,0)
9: (77047,0).
```
At six factors the alternate fifth-factor slope beta=5/56 also transports to a valid *negative* slope; keeping it avoids silently discarding constraints at the next integer step. At seven factors the positive slope 7/60 gives n+(7/60−1/9)d>=6934*10/3, excluding 23113 at eight factors when combined with the ordinary bound on d. This is an integer optimization of a certificate inequality, not a bound on prime runs or a certificate construction.

## Exact rational replay
```js
const run=()=>{const g=(a,b)=>b===0n?(a<0n?-a:a):g(b,a%b),F=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const k=g(a,b)*(b<0n?-1n:1n);return [a/k,b/k];},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],ceil=a=>a[0]>=0n?(a[0]+a[1]-1n)/a[1]:a[0]/a[1],floor=a=>-ceil(neg(a)),s=a=>a[0]+"/"+a[1];
let P=[[55,12],[56,0]],tables=[];
function support(P,t){const K=[F(0)];for(let i=0;i<P.length;i++)for(let j=0;j<i;j++)if(P[i][1]<P[j][1])K.push(F(t*(P[i][0]-P[j][0]),P[j][1]-P[i][1]));const S=[];for(const x of K){if(S.some(([y])=>cmp(x,y)===0n))continue;const vals=P.map(([n,D])=>add(F(n),mul(x,F(D,t))));const y=vals.reduce((a,b)=>cmp(a,b)<=0n?a:b);if(x[0]===0n||vals.filter(z=>cmp(y,z)===0n).length>1)S.push([x,y]);}return S.sort((a,b)=>cmp(a[0],b[0])<0n?-1:1);}
for(let t=3;t<=13;t++){const S=support(P,t);tables.push({t,P,support:S.map(w=>w.map(s))});const Q=[],R=P[0][0],U=S.map(([x,y])=>[sub(x,F(1,9)),mul(y,F(10,3))]);for(let n=Number(ceil(F(10*R,3)));;n++){let a=0n,b=BigInt((t+1)*(9*n-30*R)),bad=false;for(const [x,y] of U){const z=sub(y,F(n)),c=x[0];if(c===0n){if(z[0]>0n)bad=true;continue;}const v=mul(F(t+1),div(z,x));if(c>0){const k=ceil(v);if(k>a)a=k;}else{const k=floor(v);if(k<b)b=k;}}if(!bad&&a<=b){Q.push([n,Number(a)]);if(a===0n)break;}}P=Q;}
return tables;};
console.log(run());
```
