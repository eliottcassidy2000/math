# Replace products by least common multiples in the literal Petersen bank

The [shifted-multiple construction](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) can be tightened to **304 wraps on the plus rail and 305 on the minus rail**, even counting the full common square and keeping the separate calibration cell per edge. These are upper bounds, not optimality claims. One raw cell per edge still gives the pure flip-support bank, with the baseline not necessarily constant.

Instead of the product of the two endpoint coefficients, use their least common multiple and test that no third coefficient divides it. With coefficients (a_i), root parameter (M=UV), shifts (d_i=(ha_i-r)\bmod1536) in ([0,11]), and orders (m_i=a_iM-d_i), take (P_e=L_eM). The two endpoint tables straddle their quotient boundary. All other tables have a nonintegral limiting quotient (L_e/a_i), and hence the same quotient on both orders for large (M). This separates identifying an edge from finding a balanced factorization of its witness. Both conditions must be tracked.

The replay lists a factor pair ((x_e,y_e)) of each (L_e) with (x_e\le X), (y_e\le Y). Take (U=1536YT+1), (V=1536XT+h). Here (Y>X), so ((U-1)(V+1)>UV) eventually. The primary cell is ((x_eU,y_eV)); the calibration cell is ((x_e(U-1),y_e(V+1))). Both have the same quotient as the smaller table for each named scale except that the primary cell's quotient drops by one on the larger endpoint table. Thus after XORing the known product parities away, the two cells give the calibrated edge answer, without knowing the scale. The limit of the square radius squared divided by the smallest table order is (XY/\min a_i): (299\cdot302/297<305) and (300\cdot303/298<306). Edge slopes are distinct by the pure support test. No two cells coalesce at large (T).

Analogy for the Gilbreath comparison problem: attach the support to the least common multiple first; choose the factor placement second. Balancing an already inflated product cannot recover an aperture lost in defining the support.

## Replay

```js
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
const banks=[[297,1,299,302,[297,298,302,299,301,303,304,306,300,308],[[297,298],[101,297],[153,202],[149,302],[152,298],[76,300],[299,302],[153,302],[187,252],[299,301],[299,300],[101,300],[297,301],[44,301],[88,266]]],[1227,1535,300,303,[298,303,299,301,308,304,309,302,300,306],[[298,303],[152,298],[152,302],[299,303],[103,303],[103,300],[299,301],[299,302],[153,302],[44,301],[300,301],[76,300],[154,298],[187,252],[153,206]]]];
const mod=(x,m)=>(x%m+m)%m;
for(const [r,h,X,Y,A,F] of banks){
 for(const [i,[u,v]] of E.entries()){
  const [x,y]=F[i],L=x*y;
  if(x>X||y>Y||A.some((a,j)=>(L%a===0)!==(j===u||j===v)))throw Error('invalid factors');
 }
 const U=153600n*BigInt(Y)+1n,V=153600n*BigInt(X)+BigInt(h),M=U*V;
 const m=A.map(a=>BigInt(a)*M-BigInt(mod(a*h-r,1536)));
 if(m.some(a=>a%1536n!==BigInt(r)))throw Error('wrong rail');
 const R=BigInt(X)*U>BigInt(Y)*(V+1n)?BigInt(X)*U:BigInt(Y)*(V+1n);
 const min=m.reduce((a,b)=>a<b?a:b);
 const W=r===297?304:305;
 if(R*R>=BigInt(W+1)*min)throw Error('wrap cap');
 const rows=new Set();
 for(const [i,[x,y]] of F.entries()){
  const P=BigInt(x*y)*U*V, Q=BigInt(x*y)*(U-1n)*(V+1n);
  if(Q<=P||rows.has(P)||rows.has(Q))throw Error('product collision');
  rows.add(P);rows.add(Q);
  for(const [j,n] of m.entries()){
   const support=E[i].includes(j);
   if((P/n-P/(n+12n)!==0n)!==support||
      P/n!==Q/n||Q/n!==Q/(n+12n))throw Error('quotients');
  }
 }
}
```
