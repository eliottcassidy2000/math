# Dyadic traces versus determinant parity: order 10 to 12 at precision eight

At precision modulo 8, if two arbitrary tournaments have all power traces equal but different normalized determinants modulo 2, their common order is at least 10 and at most 12 is needed. This is about *any pair*, not just comparison with the transitive tournament.

The [logarithmic derivative criterion](https://github.com/eliottcassidy2000/math/commit/120688ed0ff75cf0f0ee5a43724f647eedefcf1d) immediately excludes sizes below 8. The exact census below rules out **all pairs** at sizes 8 and 9. There are 1490 trace signatures among the 6880 order-eight isomorphism classes. The complete extension bank of 1,761,280 order-nine boards has 33,148 trace signatures. In both banks each signature determines the whole determinant mod 2. No sharp answer for sizes 10 or 11 is asserted.

For an upper bound use the [six-vertex mod-four trace-invisible board](https://github.com/eliottcassidy2000/math/commit/242415490de0ba83bd606bddafde3e621892d67e) with row masks [40,17,35,6,13,26] and normalized determinant 1−8z^3−9z^4−12z^5−4z^6. Put two copies in ordinal sum; traces double, hence all vanish mod 8, while the determinant mod 2 is 1+z^8. More generally 2^(a−2) ordinal copies give a hidden unit at order 3*2^(a−1) modulo 2^a for a>=2.

## Exact replay

Generate all order-eight representatives by one-vertex extension and minimizing adjacency bits in outdegree order. Every possible order-nine class has a presentation extending one of these representatives; it is not necessary to canonicalize that bigger bank. To extract its normalized determinant efficiently, write its column into the old board as u and row out as 1-u. The coefficient change at z^(k+2) is minus (1-u)^T B_k u, where B_k= sum_(h=0)^k c_h A^(k-h), by Schur complementation. This is a quadratic Boolean form, evaluated on all extension masks by dropping the least set bit.

To compare two determinants of degree <=n, compare the first 2n traces: the difference of their logarithmic derivatives has numerator of degree <=2n and denominator with constant term one. Thus a match is exact at every exponent, with no division in the rounded trace series. The code uses exact Newton divisions only before reduction. Trace keys drop the universally zero first two traces.

```js
function canonical(a,n){
 const d=a.map(r=>r.reduce((s,v)=>s+v,0)),x=d.map((_,i)=>i).sort((i,j)=>d[i]-d[j]);
 const g=x.map(i=>d[i]); let ans=Infinity;
 function visit(k){if(k===n){let m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)m=2*m+a[x[i]][x[j]];ans=Math.min(ans,m);return;}
 for(let b=k;b<n&&g[b]===g[k];b++){[x[b],x[k]]=[x[k],x[b]];visit(k+1);[x[b],x[k]]=[x[k],x[b]];}}
 visit(0);return ans;
}
function decode(x,n){const a=Array.from({length:n},()=>Array(n).fill(0));for(let i=n-1;i>=0;i--)for(let j=n-1;j>i;j--){a[i][j]=x%2;a[j][i]=1-a[i][j];x=Math.floor(x/2);}return a;}
let R=[0];for(let n=2;n<=8;n++){const S=new Set;
 for(const x of R){const a=decode(x,n-1);for(const row of a)row.push(0);a.push(Array(n).fill(0));
  for(let m=0;m<1<<(n-1);m++){for(let i=0;i<n-1;i++){a[i][n-1]=m>>i&1;a[n-1][i]=1-a[i][n-1];}S.add(canonical(a,n));}}
 R=[...S];}
if(R.length!==6880)throw Error("wrong census");
function packet(a){const n=a.length,P=[a.map((r,i)=>r.map((_,j)=>+(i===j))),a],t=[0],c=[1];
 for(let k=1;k<=n;k++){if(k>1)P[k]=P[k-1].map(r=>r.map((_,j)=>r.reduce((s,v,i)=>s+v*a[i][j],0)));t[k]=P[k].reduce((s,r,i)=>s+r[i],0);let v=0;for(let j=1;j<=k;j++)v+=t[j]*c[k-j];c[k]=-v/k;}
 return {P,c};
}
function add(M,D){const n=D.length-1,T=[0];let key=0,parity=0;
 for(let k=1;k<=2*n;k++){let v=k<=n?-k*D[k]:0;for(let j=1;j<=Math.min(n,k-1);j++)v-=D[j]*T[k-j];T[k]=v&7;if(k>2)key=key*8+T[k];}
 for(let k=0;k<=n;k++)parity|=(D[k]&1)<<k;
 if(M.has(key)&&M.get(key)!==parity)throw Error("hidden determinant unit");M.set(key,parity);
}
const M8=new Map,M9=new Map;
for(const board of R){const a=decode(board,8),{P,c}=packet(a);add(M8,c.map(v=>v&7));
 const next=[];for(let k=0;k<8;k++){const b=P[k].map((r,i)=>r.map((_,j)=>{let v=0;for(let h=0;h<=k;h++)v+=c[h]*P[k-h][i][j];return v&7;}));
 const L=Array.from({length:8},(_,j)=>b.reduce((s,r,i)=>s+(i===j?0:r[j]),0)),Q=Array(256).fill(0);
 for(let u=1;u<256;u++){const j=31-Math.clz32(u&(-u)),p=u&(u-1);let v=Q[p]+L[j];for(let m=p;m;m&=m-1){const i=31-Math.clz32(m&(-m));v-=b[i][j]+b[j][i];}Q[u]=v&7;}
 next[k]=Q;}
 for(let mask=0;mask<256;mask++)add(M9,[...c,0].map((x,j)=>(x-(j>=2?next[j-2][mask]:0))&7));
}
if(M8.size!==1490||M9.size!==33148)throw Error("wrong signature counts");
```
