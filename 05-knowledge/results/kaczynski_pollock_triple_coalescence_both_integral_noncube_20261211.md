# Triple Pollock coalescence excludes two integral readers without a cube hypothesis

Consider the degree-27 opposite-composition chart, with monic integral inner \(u\) (degree 9) and outer \(w\) (degree 3), the usual two ordered three-label banks on every true nine-point fiber, and readers \(k_j\) of degree at most 13 whose difference has degree at most 11. Suppose all three outer roots have the same reduction. **The two readers cannot both be integral.** This includes the noncube-inner branch and does not assume unramified parameter roots. It does not exclude one integral and one nonintegral reader.

## Taking out the collision multiplicity

Translate the common reduced outer value to zero, so \(\bar w=U^3\). On one true fiber integral readers force all nine parameter residues to be distinct: equal parameter residues would have equal reduced label pairs, hence equal exact pairs, contrary to the pair bijection. The nine residues are the simple roots of \(f=\bar u\). Across the three true fibers, each residue has three distinct parameter lifts with the same exact label on each reader, since distinct exact labels have distinct reductions. Thus \(\bar k_j\) minus that label vanishes to order at least three at each residue. In characteristic three its derivative also vanishes to order at least three. This would spend 27 zeros on a derivative of degree at most 12 unless that derivative is zero. Hence \(\bar k_j=h_j^3\), with \(\deg h_j\le4\), and the two quartic coefficients of \(h_j\) agree by the difference degree bound.

Let \(L_i(X)=X^3-X^2-i\), \(i=1,2\). The reduction of both read divisibilities gives \(f\mid L_i(h_i)\). Both \(h_i\) are nonconstant because both readers take all three labels on each true fiber. A small gcd test over \(\mathbb F_3\) now leaves only six possibilities: all have both readers cubic (\([t^2]h_i=1\) in both), and their common monic gcd is degree 9 with zero degree-8 coefficient. Thus that gcd is \(f\). For reproducibility the full enumeration below includes 54 spurious possibilities with one constant read; the true chart excludes them before using the result.

## One fixed coefficient defeats all six

Choose reference lifts \(u_0=f\) (integer lifts of coefficients), \(w_0(U)=U^3\), and \(k_0=A t^9+B t^6+\text{terms of degree at most 3}\), where \(A\) is a unit and \(B\equiv1\bmod3\). As in [the fixed-coefficient test](./heraclitus_pollock_integral_chart_no_mod9_lift_20261211.md), the true chart polynomial is \(P_j(X)=-40X^3+25X^2+32259X+2j\). Mod 9, changing the lift of \(k_0\) affects \(P_j(k_0)\) only through \(3P'_j(k_0)\) times a polynomial of degree at most 13, so at degrees at most 22. Changing the lifts of \(w_0,u_0\) only changes \(w_0(u_0)\) at degrees at most 18, because \(w_0'\equiv0\bmod3\). Hence the degree-24 coefficient of the monic remainder is independent of the lifts. Lift the zero degree-8 coefficient of \(u_0\) as an exact zero.

Precisely, the degree-24 coefficient of \(u_0^3\) is \(3[t^6]f\) for these reference lifts. The replay checks this coefficient of \(f\) is zero as well in all six survivors. The coefficient of \(t^{24}\) in \(P_j(k_0)+40A^3u_0^3\) is therefore \(-120 A^2 B\equiv6\bmod9\), which contradicts monic divisibility. This rules out both integral readers even at triple coalescence.


```js
function check() {
const mod=x=>(x%3+3)%3;
const trim=x=>{while(x.length&&x.at(-1)===0)x.pop();return x;};
const a=(x,y)=>trim(Array.from({length:Math.max(x.length,y.length)},(_,i)=>mod((x[i]??0)+(y[i]??0))));
const m=(x,y)=>{if(!x.length||!y.length)return [];let z=Array(x.length+y.length-1).fill(0);x.forEach((u,i)=>y.forEach((v,j)=>z[i+j]=mod(z[i+j]+u*v)));return trim(z);};
const s=(x,y)=>x.map(z=>mod(y*z));
const rem=(X,Y)=>{let x=X.slice(),l=Y.at(-1);while(x.length>=Y.length){let k=x.length-Y.length,q=mod(x.at(-1)*l);Y.forEach((y,i)=>x[k+i]=mod(x[k+i]-q*y));trim(x);}return x;};
const gcd=(x,y)=>{while(y.length)[x,y]=[y,rem(x,y)];return x.length?s(x,x.at(-1)):[];};
const ps=[1,2].map(c=>Array.from({length:243},(_,i)=>{let h=Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3);let H=trim(h.slice());return [h,a(a(m(m(H,H),H),s(m(H,H),-1)),[mod(-c)])];}));
let hist=Array(13).fill(0),wins=[];
for(const [h,P] of ps[0])for(const [k,Q] of ps[1])if(h[4]===k[4]){let G=gcd(P,Q);hist[G.length-1]++;if(G.length>=10)wins.push([h,k,G]);}return {hist,wins};
}
const R=check();
const live=R.wins.filter(([h,k])=>h.slice(1).some(Boolean)&&k.slice(1).some(Boolean));
if(R.wins.length!==60 || live.length!==6 ||
   live.some(([h,k,G])=>h[4] || k[4] || !h[3] || !k[3] ||
      h[2]!==1 || k[2]!==1 || G.length!==10 || G[8] || G[6])) {
  throw Error("wrong census");
}
```
