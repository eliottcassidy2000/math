# Order 62: four cap-one profiles and a six-deletion barrier

The [unrestricted cap-one upper bound is 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md); the lower bound at cap two is 648. We do not close either bound. But a hypothetical 651-edge graph must lie in the following four profiles. Here H is the set of degree-22 vertices, and z counts triangles disjoint from H.

| Number in H | Degrees less than 20 | Possible z after the tests |
|---:|---|---|
| 36 | five 18s | 0,1 |
| 37 | six 18s | 0,1,2,3,4 |
| 37 | one 16 and four 18s | 0,1,2 |
| 37 | two 16s and two 18s | 0,1 |

Every remaining degree not shown is 20. On the construction side, no modification of the named 648-edge graph deleting at most **six** old edges can gain edges, even with unrestricted placement of the additions.

## 1. The degree collapse at 651

Write \(x=d(v)/2-10\), \(P=\sum_{x>0}x\), \(h=\#\{x>0\}\), \(L=P-31\), and \(T=217\). There are at most two high vertices per triangle, since its degree sum is at most 64. The previous incidence inequality gives \(7h-3P\ge124\). For a high v, let \(k_v\) count its pages with no other high vertex, and let \(a_v\) sum negative neighbor charges in absolute value. The local inequality gives \(k_v+a_v\ge20x_v-17\), and \(\sum_H k_v\le K=434-10h-P\). These are the degree charges of the [missed-page proof](https://github.com/eliottcassidy2000/abstract-structures/blob/81edc0d68dff09378a780979377a27523c651c49/abstract-concepts/erdos600-missed-page-gram-square-order62.md) specialized to this row.

In particular \(31\le h\le39\), \(P\le49\), and \(L\le18\). Since \(k_v\le10+x_v\), no high charge can exceed 2. If a charge 2 occurs then \(a_v\ge11\), and summing \(k_v\ge23-L\) over the \(P-h\) vertices of charge 2 yields \((P-h)(23-L)\le K\). Every possible integer pair with \(P>h,\ P\ge42,\ 10h+P\le434,\ 7h-3P\ge124\) fails this test. Hence all high charges equal 1.

## 2. Keep the support of the missed-page matrix and the negative partition

With high charges all 1, let J be the high induced adjacency, \(d=J1,\ s=\sum d_i,\ t=\sum d_i^2,\ w=d^\top Jd\). Use \(X=\Pi(6I+J)\), where \(\Pi\) centers on H. The [Gram-square argument](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) gives \(0\ge12\operatorname{tr}X^\top(J-I)X+\operatorname{tr}X^\top M X\), with M the nonnegative, zero-diagonal missed-page correction. Crucially, \(M_{ij}\ne0\) requires a nonedge of J. On that support the uncentered row inner product of \(6I+J\) is nonnegative (a common-neighbor count). Each centering cross term costs at most \(17^2/h\); the squared common mean adds at least \((6+s/h)^2/h\). Thus the negative M contribution is at worst
\[
 -2(8h-s+18L)\,[2\cdot 17^2-(6+s/h)^2]/h .
\]
This sharpens a generic row-norm bound without assuming the neighborhoods are saturated. Use the same trace expansion as in the Gram-square argument and \(t\le11s,\ w\le121s\); their coefficients are negative for \(s\le11h\). The exact checks below exclude \(h=38,39\). The earlier [weighted-Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md) already excludes \(L=0,1,2,3\).

For the remaining cases use its corrected matrix \(C=J+M/10\), with second eigenvalue at most 1.1. Improve its Perron bound by remembering each negative vertex's charge separately. If z has charge \(-a\), its contribution to the number of high neighbors of v which also see z is at most \(10-a\) when v does not see z, and at most 1 otherwise, by unique pages. Choose \(r_a=a/(\lambda+9-a)\), and \(F_v=1+\sum_{z\sim v,\ x_z<0}r_{-x_z}\). Choose \(\lambda\ge8+\sum_{z:x_z<0}(10+x_z)r_{-x_z}\) with \(\max F\le5\) (our choices meet the stronger \(1+\sum r_a<2\)). Then \(CF\le\lambda F\): the J row contributes \(d_v+\sum (10-a)r_a-\sum_{z\sim v}(9-a)r_a\); the M row contributes at most \(\delta_v\max F/5\) for the missed-page count \(\delta_v=8-d_v+\sum_{z\sim v}a\). Replace \(d_v+\delta_v\max F/5\) by \(8+\sum_{z\sim v}a\) and use \(a-(9-a)r_a=\lambda r_a\). This treats one degree-16 vertex differently from two degree-18 vertices of the same aggregate charge.

For a positive parameter r, the polynomial \(P_r(x)=(1.1-x)(x+r)^2\) is nonnegative on the nonprincipal spectrum of C. Since \(\operatorname{tr}C=0,\ \operatorname{tr}C^3\ge0,\ \operatorname{tr}C^2\ge s\), and \(1.1-2r<0\), a necessary bound is
\[
 (1.1-2r)s+1.1r^2h+(\lambda-1.1)(\lambda+r)^2\ge0.
\]
Here \(s=2(11h-217)+2z\) by counting pages with zero, one and two high vertices. Check all negative-charge partitions for L=4,5,6 with r=5.2,5.2,5.4. The table is precisely what survives.

## 3. Six deletions on the 648-edge witness

The [five-deletion argument](https://github.com/eliottcassidy2000/math/blob/361f462ad99092a34b599865385409a2a713ca88/research/erdos600_order62_connected_repair_certificates_five_20261214.md) factors a deletion set into connected components of its minimal single-addition certificates. Its proof applies unchanged. To certify size six, compute all certificates up to that size for the 242 nonedges with at most eight original pages. This gives 113,120 inclusion-minimal certificates counting the named nonedge. For connected supports of exactly six deletions the histogram, in order from one through seven individually eligible insertions, is
\[
 (107176,185516,198740,23064,4776,400,48).
\]
The earlier five rows agree with the original replay. A gaining set of size at most six must contain a gaining component. No component at size at most five has enough candidates, so the full deletion set must be one of the 48 six-supports with seven candidates. All seven must then be inserted. On doing that, the resulting graph necessarily has 11, 12 or 13 over-cap edges (in 8, 32 and 8 cases respectively). Even the connected ties fail: none of the 400 sets with six candidates or the 48 with seven admits a legal six-insertion subset. The conclusion about ties is **only** for connected supports; the conclusion about gains is unrestricted as to the connectivity of the six deleted edges. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/4e95a19525f3e4a43fcdb300b2e6cf7dc1284fec/research/replay_erdos600_order62_six_deletion_joint_certificate_20261214.js) uses two 32-bit masks for each common-neighbor intersection and collision-free string encoding for support keys (six 10-bit edge slots would no longer fit exactly in a JavaScript Number). It indexes supports by all one- or two-edge remainders near the size limit, rather than joining every intersecting pair there.

Thus neither perturbing this graph by six deletions nor the listed moment constraints settle the four-edge gap to a 652-edge construction. The unrestricted order-62 comparison and [Erdős #600](https://www.erdosproblems.com/600) remain open.

## Integer profile replay

```js

for(let h=31;h<=39;h++)for(let P=h+1;10*h+P<=434&&3*P<=7*h-124;P++){
 const L=P-31,K=434-10*h-P;
 if(L<11||P>49)continue;
 if((P-h)*(23-L)<=K)throw Error("high-degree collapse");
}
for(const h of [38,39]){
 let lower=null;
 for(let s=2*(11*h-217);s<=Math.min(11*h,8*h+18*(h-31));s+=2){
  const delta=8*h-s+18*(h-31);
  const num=h*h*(-36*h+11*s)-2*h*(36*(s-h)+12*(11*s-s)+121*s-11*s)+(s-h)*(36*h+23*s);
  const error=2*17*17*h*h-(6*h+s)**2;
  const cert=12*num*h-2*delta*error;
  if(cert<=0)throw Error("large-h Gram bound");
  lower=lower===null?cert:Math.min(lower,cert);
 }
 console.log({h,lower,scale:h**3});
}

function parts(n,x=n){if(!n)return [[]];const z=[];for(let j=1;j<=Math.min(n,x);j++)for(const y of parts(n-j,j))z.push([j,...y]);return z;}
function test(L,neg){
 const h=31+L,T=217,z=L===6?540:520,cap=(x)=>{
  let den=1n,top=0n;
  for(let a of neg){const val=BigInt(x+1000*(9-a));top=top*val+den*BigInt(1000000*(10-a)*a);den*=val;}
  return BigInt(x-8000)*den>=top;
 };
 let x=8000;while(!cap(x))x++;
 // lambda = x/1000, z = z/100. P(λ) polynomial certificate scaled by 10^9.
 const poly=(s)=>BigInt(1100000000-20000000*z)*BigInt(s)+110000n*BigInt(z*z*h)+BigInt(x-1100)*BigInt(x+10*z)**2n;
 const survived=[];for(let w=0;;w++){let s=2*(11*h-T)+2*w;if(s>Math.min(11*h,8*h+18*L)||poly(s)<0n)break;survived.push(w);}
 return [neg,x,survived];
}
const out=[4,5,6].map(L=>[L,parts(L).map(v=>test(L,v)).filter(x=>x[2].length)]);
const expected=[[4,[]],[5,[[[1,1,1,1,1],10441,[0,1]]]],[6,[[[1,1,1,1,1,1],10863,[0,1,2,3,4]],[[2,1,1,1,1],10812,[0,1,2]],[[2,2,1,1],10762,[0,1]]]]];
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("spectral profiles");
console.log(out);

```
