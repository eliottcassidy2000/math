# The discriminant pairing of the Hoffman–Singleton triangle lattice

The [discriminant group calculation](https://github.com/eliottcassidy2000/math/commit/7da9a9909cb5d228cc61ff7b1183309b9ca8bb6e) tells how many denominators survive projection. The **pairing** tells which fractional classes can be glued without creating nonintegral inner products.

Let $L\subset\mathbb Z^{525}$ be the saturated span of the switch triangles, and let $K=L^\perp\cap\mathbb Z^{525}$. The bilinear form on $K^*/K$ is as follows. In an odd-prime row, the determinant is that of the unit matrix after the displayed denominator is removed; its squareclass is independent of basis.

| Prime and denominator | Rank | Pairing |
|---|---:|---|
| $2$, denominator $2$ | 1 | $[1]/2$ |
| $2$, denominator $4$ | 20 | ten blocks $\begin{pmatrix}0&1\\1&0\end{pmatrix}/4$ |
| $3$, denominator $3$ | 22 | nonsquare determinant (representative $2$) |
| $5$, denominator $5$ | 19 | nonsquare determinant (representative $2$) |
| $5$, denominator $25$ | 2 | nonsquare determinant (representative $3\bmod5$) |
| $7$, denominator $7$ | 2 | nonsquare determinant (representative $6$) |

The discriminant forms of $K$ and $L$ are negatives of one another by orthogonal projection in the ambient unimodular lattice. In this example each block is isometric to its own negative: at 5, $-1$ is square; the odd-prime layers at 3 and 7 have even rank; the binary line and split planes are unchanged up to multiplying one basis vector by a unit. This is a statement about the **bilinear** discriminant form, not a claim about a chosen quadratic refinement.

For example, largest subgroups on which the pairing vanishes identically have orders $2^{20}$, $3^{11}$, $5^{11}$, and $7$ at the four primes. The upper limits follow from $|U|^2\le|K^*/K|$ locally. They are attained by a line in each binary split plane, by split forms at 3 and 7 (the nonsquare determinant is $(-1)^{\text{rank}/2}$ up to a square), and at 5 by nine split lines in the rank-19 layer plus the multiples of 5 in the rank-two denominator-25 layer. Thus the residual anisotropy does not show up in the group order alone.

## Projection and congruence certificate

Let $P=N/105000$ be the kernel projector from [the 50-coordinate formula](https://github.com/eliottcassidy2000/math/commit/7da9a9909cb5d228cc61ff7b1183309b9ca8bb6e). The generators $Pe_i$ of $K^*$ have Gram $P$ since $P^2=P=P^\top$. Modulo the radical their pairing is the discriminant pairing on $K^*/K$: an element is in the radical exactly when its inner products against all of $K^*$ are integral, which means it belongs to $K$. At $p$ with $105000=p^eu$, reduce $u^{-1}N$ modulo $p^e$ and interpret the answer divided by $p^e$.

Use simultaneous row and column operations, not unrelated Smith operations. Pick the least valuation among the active entries. An odd-prime off-diagonal unit at that level produces a diagonal pivot by taking a sum of basis vectors, because 2 is a unit. At 2, if no diagonal pivot occurs at that level, retain the nonsingular two-by-two block and subtract its paired Schur complement. This diagonalizes orthogonally by homogeneous denominator layers. The replay gives exact block numerators; at denominator 4 all ten binary pairs have zero diagonals and off-diagonal units 1 or 3. At odd primes the product of one-dimensional unit coefficients gives the listed determinants.

The [signed face-lattice gluing](https://github.com/eliottcassidy2000/math/commit/2ac54f0e5fc71864094bdc354141b92c407dc5dc) motivated testing the pairing beyond saturation. The [visible three-chart transport](https://github.com/eliottcassidy2000/math/commit/a551edebf2f7181e88b2c9d233af56d10917151f) has far larger compatibility conditions, but that is a rational transport constraint, not this Euclidean discriminant.

```js
function replay(){

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');
const M=[...Y,...E],c=M.map((_,i)=>i<350?1:-5),part=[...par,...E.map(()=>2)];
for(let p=0;p<3;p++)for(let i=0;i<50;i++){
 let v=0;for(let j=0;j<M.length;j++)if(part[j]===p&&M[j].includes(i))v+=c[j];
 if(v!==[70,70,-35][p])throw Error('chart sums');
}
for(let i=0;i<50;i++)for(let j=0;j<50;j++){
 let v=0;for(let k=0;k<350;k++)if(Y[k].includes(i)&&Y[k].includes(j))v++;
 if(v!==(i===j?140:H[i].includes(j)?20:60))throw Error('endpoint Gram');
}
const adj=H.map(R=>Array.from({length:50},(_,i)=>+(R.includes(i))));
const PP=M.map((R,i)=>Array.from({length:50},(_,j)=>c[i]*R.reduce((v,k)=>v+20*+(j===k)-10*adj[j][k]+1,0)));
const N=PP.map((R,i)=>M.map((Q,j)=>7*c[j]*Q.reduce((s,k)=>s+R[k],0)+200*(3*+(part[i]===part[j])-1)));
for(const [i,j,k] of C)for(let z=0;z<525;z++)if(N[i][z]+N[j][z]+N[k][z])throw Error('not in kernel');

function form(p,e){
 const n=N.length,mod=p**e,V=105000/mod;
 const red=(x,m=mod)=>(x%m+m)%m;
 function inv(a,m){for(let h=1;h<m;h++)if(red(a*h,m)===1)return h;throw Error("nonunit");}
 const u=inv(V,mod), A=N.map(r=>r.map(x=>red(x*u)));
 const val=x=>{if(!x)return e;let j=0;while(x%p===0){j++;x/=p;}return j;};
 const blocks=[];
 function swap(i,j){if(i===j)return;[A[i],A[j]]=[A[j],A[i]];for(const row of A)[row[i],row[j]]=[row[j],row[i]];}
 for(let k=0;k<n;){
  let v=e,i=-1,j=-1,diag=-1;
  for(let r=k;r<n;r++)for(let s=r;s<n;s++){const z=val(A[r][s]);if(z<v){v=z;i=r;j=s;diag=-1;}if(r===s&&z===v)diag=r;}
  if(v===e)break;
  if(diag<0&&p!==2){
   for(let t=k;t<n;t++)A[i][t]=red(A[i][t]+A[j][t]);
   for(let t=k;t<n;t++)A[t][i]=red(A[t][i]+A[t][j]);
   diag=i;
  }
  const d=p**v,m=mod/d;
  if(diag>=0){
   swap(k,diag);const a=A[k][k]/d,h=inv(a,m);
   for(let r=k+1;r<n;r++)for(let s=r;s<n;s++)A[s][r]=A[r][s]=red(A[r][s]-d*red(A[r][k]/d*h,m)*(A[s][k]/d));
   blocks.push([e-v,a]);k++;
  }else{
   swap(k,i);if(j===k)j=i;swap(k+1,j);
   const a=A[k][k]/d,b=A[k][k+1]/d,c=A[k+1][k+1]/d,h=inv(a*c-b*b,m);
   for(let r=k+2;r<n;r++)for(let s=r;s<n;s++){
    const x=A[r][k]/d,y=A[r][k+1]/d;
    A[s][r]=A[r][s]=red(A[r][s]-d*(red((c*x-b*y)*h,m)*(A[s][k]/d)+red((a*y-b*x)*h,m)*(A[s][k+1]/d)));
   }
   blocks.push([e-v,a,b,c]);k+=2;
  }
 }
 return blocks;
}
const out=[[2,3],[3,1],[5,4],[7,1]].map(([p,e])=>[p,form(p,e)]);
if(JSON.stringify(out)!=="[[2,[[2,0,3,0],[2,0,1,0],[2,0,3,0],[2,0,1,0],[2,0,1,0],[2,0,1,0],[2,0,1,0],[2,0,3,0],[2,0,3,0],[2,0,3,0],[1,1]]],[3,[[1,2],[1,2],[1,1],[1,1],[1,1],[1,1],[1,2],[1,1],[1,1],[1,2],[1,1],[1,2],[1,1],[1,2],[1,1],[1,1],[1,2],[1,1],[1,2],[1,1],[1,1],[1,2]]],[5,[[2,13],[2,16],[1,2],[1,4],[1,3],[1,2],[1,1],[1,4],[1,4],[1,3],[1,3],[1,4],[1,1],[1,1],[1,1],[1,2],[1,4],[1,4],[1,3],[1,3],[1,3]]],[7,[[1,6],[1,1]]]]")throw Error("congruence blocks");
return out;
}
console.log(replay());
```
