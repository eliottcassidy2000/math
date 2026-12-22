# Repunit cube: two-lane boundary saves almost one full decimal register

Extends [Hardy's 18L+1 cubic upper and Prouhet higher-lift scheme](https://github.com/eliottcassidy2000/math/commit/175eaa94d40b28829fdbecd1fd5656ceccd0aa2f), and [sharp 11L square saturation](https://github.com/eliottcassidy2000/math/commit/f07b703a69566c8c8da2dd76237f1485ab73f36b). Put M=10^L−1, A_N the binary decimal word bank. **New upper:** A_(17L+2) surjects mod M³ for every L>=2 (and L=1 saturates earlier). **New lower:** for every L>=10000, A_(13L+floor(2L/15)) does NOT surject mod M³. Neither bound is asserted sharp. The {6,7} bank is a translate. Pi-specific excluded late residues are still missing.

## 1. Replace the single 19-row boundary with two 18-row lanes

In a t-row column use moments u=count, v=sum j eps_j, w=sum binom(j,2) eps_j. The residue is U+MV+M²W for U,V,W the respective decimal-weighted sums of moments. Let W_t(u,v) denote the exact attainable w set. A bitset DP constructs it: when row j is appended, in descending u use W[u+1,v+j] |= W[u,v] shifted binom(j,2). Initial W[0,0]={0}. This enumerates every subset, no approximation.

Assign 18 rows to columns 0 and1, and 17 rows to all remaining columns. The largest exponent is 17L+1, so N=17L+2. The following two kinds of finite certificates suffice:
- In t=17, every u=4,...,13 admits ten consecutive v for each of which w has a chain of span>=19 and successive gaps<=2 (as in Hardy's certificate).
- In the pair of t=18 columns, for every (u0,u1) in [4,13]^2 EXCEPT (4,4),(4,6),(4,12), there are ten consecutive v0 and ten consecutive v1 such that for every pair of choices W_18(u0,v0)+10 W_18(u1,v1) contains 200 consecutive integers. Complementing both selections gives the same conclusion for (14,5),(14,11),(14,13), from the good pairs (4,13),(4,7),(4,5).

For any prescribed A mod M choose u_i in [4,13] (add four to the ordinary digits of A−4M/9 mod M). If its first pair is (4,6) or (4,12), add 10 to u0 and subtract 1 from u1, yielding a good pair (14,5) or (14,11). If first pair (4,4), carry the borrow through the initial run of fours: replace first count by14, each subsequent four in that run by13, decrement the first non-four by1. The weighted low sum remains identical and the boundary is (14,13). If all counts are four, replace all by13, adding exactly M and obtaining good pair (13,13). All other counts remain within [4,13]. This step changes only the count representation, not the low residue.

Once counts are fixed, the certified ten consecutive v intervals cover M in the decimal weighted sum, hence realize any middle residue after carrying U. The corresponding two-lane W set contains an interval of span199. At the subsequent column i=2 the shifts of this interval by 10^2 times the gap<=2 chain overlap or abut; width grows by at least19*10^2. Inductively the span before each column i is at least 2*10^i−1 (the inequality propagates since adding 19*10^i is even more than needed). Thus after the last column W contains a contiguous interval of width >=2*10^L−1 >M, and can match every high residue after the actual lower carries. This reduces Hardy's 18L+1 bound by L−1 bits, without discarding the compatibility of the three moments.

## 2. A coupled carry lower: condition on two fixed lower residues

For N=13L+r, 0<=r<=L, columns i<r have t14 rows and others t13. Demand U mod M=A=2M/9 (all low digits 2) and (V+α_last) mod M=B=M/9 (all middle digits1). Cyclic low counts satisfy u_i=2+10α_i−α_(i−1), where α_last=(U−A)/M is 0 or1 and the recurrence forces all α in {0,1}. The middle counts satisfy v_i=1+10β_i−β_(i−1), with the first lane's incoming β replaced by β_last+α_last. Since 0<=v_i<=91, all carries lie inside [-1,12] (the actual middle quotient is nonnegative and <=11). Thus every (U,V,W) giving these two lower residues can be counted by a finite carry path on 28 states (α,β).

For t=13,14 define the nonnegative integer matrix T_t indexed by those states, from (a,b) to (c,d) with weight |W_t(2+10c−a,1+10d−b)|. A path counts the possible remaining moments, not all bit words with those same moments; each high residue is determined by a path and its moments. The twisted first-lane condition reduces the admissible paths further, so the number of high residues is at most 28 times the maximum row sum of T14^r T13^(L−r). These are exact weighted finite state matrices of sizes 28, distinct from the earlier modulo-M square lower.

Integer certificates below give ||T13^93||∞ <=(83/10)^93, ||T14^77||∞ <=(323/10)^77 and ||T13||∞=10, ||T14||∞=38. Consequently the number of reachable high residues is bounded by
28*(100/83)^92*(380/323)^76 * 8.3^(L−r)*32.3^r.
At r=floor(2L/15), divide by 10^L; each full 15-lane block incurs ratio R=83^13*323²/100^15<1, and the residual at most 1 (check 323*83^7<100^8). For L>=10000 there are >=666 whole blocks and the exact rational comparison below bounds this ratio by <1/2 including the prefactor. Since M>10^L/2, some high residue is absent. This yields a rigorous asymptotic lower coefficient 197/15≈13.1333 rather than just the binary counting coefficient 3log₂10≈9.966. No optimality asserted.

## 3. Exact replay

```js
function dp(t){
 let V=t*(t-1)/2,D=Array.from({length:t+1},()=>Array(V+1).fill(0n));
 D[0][0]=1n;
 for(let j=0;j<t;j++)for(let u=j;u>=0;u--)
  for(let v=0;v<=j*(j-1)/2;v++)if(D[u][v])
    D[u+1][v+j]|=D[u][v]<<BigInt(j*(j-1)/2);
 return D;
}
function vals(b){let s=b.toString(2),out=[];for(let i=0;i<s.length;i++)if(s[s.length-1-i]==="1")out.push(i);return out}
function hasRun(b,n){let d=1,acc=b;while(2*d<=n){acc&=acc>>BigInt(d);d*=2;if(!acc)return false}if(n>d)acc&=acc>>BigInt(n-d);return !!acc}
function chainSpan(list){let m=0,a=-1,b=-1;for(let x of list){if(b<0||x-b>2)a=x;b=x;m=Math.max(m,b-a)}return m}
let I=dp(17);
for(let u=4;u<=13;u++){
 let ok=false;for(let v=0;v+9<I[u].length;v++)if(I[u].slice(v,v+10).every(b=>chainSpan(vals(b))>=19)){ok=true;break}
 if(!ok)throw Error("interior");
}
let A=dp(18).map(row=>row.map(vals)),Z=A.map(row=>row.map(xs=>xs.reduce((s,x)=>s|(1n<<BigInt(10*x)),0n)));
let starts=[[[-1,-1],[23,35],[-1,-1],[23,40],[23,47],[23,55],[23,64],[23,74],[-1,-1],[23,103]],[[26,23],[23,26],[23,31],[23,36],[23,43],[23,51],[23,60],[23,70],[23,82],[23,94]],[[31,23],[28,26],[28,31],[28,34],[28,41],[28,49],[28,58],[28,68],[28,82],[28,94]],[[37,17],[34,25],[34,30],[34,34],[34,41],[34,49],[34,58],[34,68],[34,81],[34,93]],[[43,19],[41,23],[41,28],[41,34],[41,41],[41,49],[41,58],[41,68],[41,79],[41,91]],[[51,19],[49,23],[49,28],[49,34],[49,41],[49,49],[49,58],[49,68],[49,79],[49,91]],[[60,23],[58,23],[58,28],[58,34],[58,41],[58,49],[58,58],[58,68],[58,79],[58,91]],[[71,23],[68,25],[68,30],[68,34],[68,41],[68,49],[68,58],[68,68],[68,81],[68,93]],[[82,23],[79,26],[79,31],[79,34],[79,41],[79,49],[79,58],[79,68],[79,82],[79,94]],[[94,23],[91,26],[91,31],[91,36],[91,43],[91,51],[91,60],[91,70],[91,82],[91,94]]];
for(let a=4;a<=13;a++)for(let b=4;b<=13;b++){
 let [v0,v1]=starts[a-4][b-4];
 if(v0<0){if(a!==4||![4,6,12].includes(b))throw Error("bad pair list");continue}
 for(let i=v0;i<v0+10;i++)for(let j=v1;j<v1+10;j++){
  let z=0n;for(let x of A[a][i])z|=Z[b][j]<<BigInt(x);
  if(!hasRun(z,200))throw Error("boundary");
 }
}
for(let [t,num,power,rowMax] of [[13,83,93,10],[14,323,77,38]]){
 let D=dp(t).map(row=>row.map(b=>BigInt(vals(b).length))),st=[];
 for(let a=0;a<=1;a++)for(let b=-1;b<=12;b++)st.push([a,b]);
 let T=st.map(([a,b])=>st.map(([c,d])=>D[2+10*c-a]?.[1+10*d-b]??0n));
 let w=st.map(()=>1n);
 for(let j=1;j<=power;j++){
  w=T.map(row=>row.reduce((a,v,i)=>a+v*w[i],0n));
  if(j===1&&Math.max(...w.map(Number))!==rowMax)throw Error("row bound");
 }
 if(!w.every(x=>x*10n**BigInt(power)<=BigInt(num)**BigInt(power)))throw Error("norm");
}
let Cnum=28n*100n**92n*380n**76n,Cden=83n**92n*323n**76n;
let rn=83n**13n*323n**2n,rd=100n**15n;
if(!(rn<rd && 323n*83n**7n<100n**8n && 2n*Cnum*rn**666n<Cden*rd**666n))throw Error("large L");
```

Archive bridges: [third shared carry moment becomes a rectangular tournament cut](https://github.com/eliottcassidy2000/math/commit/d3d41a6ce9b82ed4e65036b8ceb2921ef2bf10af) explains why a two-column overlap deserves a separate exact test; [Prouhet apex common-boundary padding](https://github.com/eliottcassidy2000/math/commit/9a36d7cca90601dc586dfc1713cd0d851d63423c) motivates relocating a boundary count instead of adding a whole row; [synchronized whole-radix Prouhet fault read](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54) warns against independent high/low budgets, hence the coupled carry-state lower. These are actual arithmetic transfer bounds not a universal pi exponent theorem.
