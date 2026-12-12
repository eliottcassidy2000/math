# Matroid basis covers for the common-sign Gilbreath switch

**Exact finite certificates and one uniform theorem.** In the common-sign switch model, no proper subbank is denser than the full bank at any depth \(8\le d\le31\), for the explicit signed-Pascal construction. This gives the exact packing exponent in the common-sign class at every one of these depths, not just a count of dimensions. At \(d=2^m-2\) the exponent 2 follows at all depths from a triangular two-half certificate. Earlier branch-dependent signs are outside these results.

## Replace all-subset search by a basis cover

Use [the common-sign switch and its popcount codimension](riemann_gilbreath_common_sign_switch_popcount_codimension_20261212.md). It starts with the raw gap perturbation \((1,-1)\), follows the adjacent absolute differences of that perturbation for \(d-1\) rows (taking positive comparison sign at zeros), then makes one linear difference. This selects \(s=2^{\mathrm{popcount}(d+1)}\) nonzero final constraints, for \(d\ge2\). The constrained site chart has \(n=2d+4\) slots, including both versions of the moved point, and rank \(R=n-s\). Write the constraint matrix \(C\) in site coordinates by substituting the midpoint of the two moving slots and clearing its denominator. The legal signed history is realized by prescribing the last midpoint comparisons and integrating backward with positive offsets, as in the source.

A set \(I\) of \(R\) sites is a basis of the linear forms on the chart exactly when the \(s\) columns of \(C\) outside \(I\) are an invertible square matrix: one solves for those \(s\) sites after prescribing the data on \(I\). To certify optimal density \(n/R\), make \(b\) copies of each site and partition them into \(a\) bases, with \(a/b=n/R\). Then every subset \(J\) obeys
\[
 b|J|=\sum_{I\ {\rm a\ chosen\ basis}} |I\cap J|
    \le a\operatorname{rank}(J),
\]
since each \(I\cap J\) is independent. This is the certificate form of [Edmonds's matroid partition theorem](https://nistdigitalarchives.contentdm.oclc.org/digital/collection/p16009coll6/id/88240/). A nonzero determinant modulo the fixed prime 10007 proves the rational determinant is nonzero. Thus the output certificates can be verified without trusting either the exchange search or finite-field rank agreement on arbitrary subsets.

The replay has **346** complementary basis sets across depths 8–31. For example:
- depth 8: \(20/16=5/4\);
- depth 9: \(22/18=11/9\);
- depth 14: \(32/16=2\);
- depth 22: \(48/32=3/2\);
- depth 29: \(62/46=31/23\).

The full bank attains its ratio; the certificate shows no smaller subset exceeds it. Since minimum codimension supplies the same ratio as a lower bound for every common-sign history, and [rank density gives the packing exponent](riemann_admissible_affine_motif_packing_rank_density_law_20261212.md), these are exact exponents for the class in the checked range.

## A two-half theorem for all depths

Number the sites in order, inserting the alternate mark immediately after the original. Divide into halves of \(d+2\) sites each, one marked variant in each half. For a final comparison starting at position \(i\), its signed point stencil has nonzero left endpoint at column \(i\), and nonzero right endpoint at column \(i+d+2\) in this expanded indexing. This is because each ordinary endpoint has a unique path through the signed adjacent differences. When the ordinary endpoint itself is the moving mark, using its midpoint gives both of its expanded coordinates nonzero, and the displayed endpoint is still the extreme one.

Keep whichever final rows are required by the switch. Their distinct left endpoints give a triangular nonsingular minor in the left half; their distinct right endpoints give one in the right half. Thus restriction to either half is injective on the space of relations, and each half is an independent set in the point-form matroid. This shows \(\gamma\le2\) for every common-sign history, even if it uses more than the minimum folds. When \(d=2^m-2\) the Pascal support has \(d+2\) entries and \(R=d+2\), so the two halves are themselves bases. The uniform exponent 2 follows for the minimal history; all histories have the same number of available rows at such depths, and hence cannot improve it.

For the remaining depths beyond the table, \(\gamma=n/R\) is an observed pattern, not a general assertion.

## Archive draws and replay

- [Hadamard × tournament determinants](https://github.com/eliottcassidy2000/math/commit/22bb23520c20903cf52340bbbaa71ecf985e175f): rank witnesses as concrete minors rather than a statistical score.
- [Ferrers matching transportation bounds](https://github.com/eliottcassidy2000/math/commit/e57be0b0454b6e378daf4d9405182db4c7f811cd): an object can be certified by a finite integral allocation. Here the allocation balances how often each marked form lies in an independent set.
- [Petersen-product audit](https://github.com/eliottcassidy2000/math/commit/dc78b938ba5d7db9562a9e95a8018b49fb8c3ebd): separate the construction algorithm from an independently checkable certificate. The following replay does not run the exchange search.

```js

const certificates=[[8,16,5,4,["c03","30300","c0c0","3030","c000c"]],[9,18,11,9,["2805","41402","30300","c0c0","280030","14000c","32002","d001","b80","200460","180018"]],[10,16,3,2,["f00f","f0f00","f000f0"]],[11,22,13,11,["22022","11011","888800","444400","2000380","1200044","900018","4a0004","58002","6801","1700","22000c0","1100028"]],[12,20,7,5,["4cc013","3333000","c000fc0","3c0003c","3f0003","df80","c80206c"]],[13,22,15,11,["2a8055","15417000","140fc0","2aa00038","154a0006","15b801","200047e0","1aa0001c","55b0002","4be01","280041f0","16a8000c","1578002","7f01","2a8000aa"]],[14,16,2,1,["ffff0000","ffff"]],[15,32,17,16,["20001","100010000","80008000","40004000","20002000","10001000","8000800","4000400","2000200","1000100","800080","400040","200020","100010","80008","40004","200000002"]],[16,32,9,8,["c0003","300030000","c000c000","30003000","c000c00","3000300","c000c0","300030","c0000000c"]],[17,34,19,17,["280028","140012","200030001","c000c000","30003000","c000c00","3000300","c000c0","2800000030","140000000c","100200006","c0100001","300a0000","c050000","300c000","c03000","2800000c00","1400000300","3000000c0"]],[18,32,5,4,["f0000f","f000f0000","f000f000","f000f00","f0000000f0"]],[19,38,21,19,["2200088","1100044","480022","4000060001","300018000","c0006000","30001800","c000600","20000800180","12000000060","9000000018","802000014","601000002","180400001","60280000","18140000","4830000","2200000c000","11000003000","8800000c00","4400000300"]],[20,36,11,9,["cc00066","1003300019","f000f0000","f000f000","cc000000f00","330000000f0","f0c00000c","f3000003","df8000","c8000207800","36000000780"]],[21,38,23,19,["2a8000aa","15400055","3c003c0000","3c003c000","2a8000003c00","1540000003c0","3c20000038","3d8000006","7b80001","20000047e000","1a8000001e00","560000001e0","1e2000001c","1de000002","1be0001","28000041f000","168000000f00","170000000f0","f2800000c","d7800002","7f0001","2a800000f000","154000000f00"]],[22,32,3,2,["ff0000ff","ff00ff0000","ff000000ff00"]],[23,46,25,23,["202000404","101000202","80800101","4040400010","2020200008","101010100000","80808080000","40404040000","2000000038000","1020000006000","810000001800","408000000420","204000000180","102200000040","81100000020","40880000010","460000008","1c000004","2c00002","1300001","20000000e0000","100000001c000","820000003000","410000000840","208000000280"]],[24,44,13,11,["c0c000606","10303000111","40c0c0c00008","303030300000","c0000000fc000","30c0000003820","c300000003c0","30cc00000030","33c000000c","3d800003","80000027e0000","608000001f000","1860000000cc0"]],[25,46,27,23,["2828000505","41414000212","1030303000008","c0c0c0c00000","280000003f0000","1428000000f000","3140000000b20","c328000000c0","d700000030","fa00000c","5f80002","2800000007c001","14280000003c00","3142000000380","c31800000060","c780000018","7b000006","20000004f80001","1800000007e000","6280000001e00","19420000001c0","439800000030","47c000000c","3bc00002","200000043e0001","1820000001f000","6180000000cc0"]],[26,40,7,5,["10f0f000070f","f0f0f0f000000","f0000000fff000","ff00000000ff0","fff0000000f","f7ff8000","f0e000080078f0"]],[27,50,29,25,["22220001111","111110000222","888888000044","44444444000000","200000003f80000","12200000007c000","91200000002c08","48920000000380","44d2000000060","de00000018","1ee000004","11f80002","222000000078001","111200000007800","88920000000700","444920000000c0","4dc00000030","3ec000008","13f00004","2220000000f0002","11120000000e001","88900000001e00","444a00000001c0","5f000000030","fe0000008","1fc00004","2200000003e0002","11200000001e001","89200000001c80"]],[28,44,15,11,["cccc0003333","333333330000000","c0000000fffc000","3ccc00000003fc0","333fc00000003c","3fdf800003","c800000207ff800","36ccc00000007e0","1333fc0000001c","3dff80003","cc800002007fe00","336cc80000001f0","1337fc000000c","3fff0003","cccc0000000cccc"]],[29,46,31,23,["2aaa80005555","1555415570000000","14000fff8001","2aaaa00000003f80","15554b8000000078","147fbc000006","2800000043ffc001","16aaa00000003f80","1555f8000000078","7fbf000006","2a00000040ffe001","15aaa00000001fc0","555fe000000038","1fbfc00006","2a800000403ff001","156aa80000000fc0","1557f800000038","7bff00006","2aa00000400ff801","155aa800000007e0","557fc0000001c","3bffc0002","2aa800004003fc01","1556aa00000003e0","155ff0000001c","bfff0002","2aaa00004000fe01","1555aa00000001f0","55ffa000000c","5fff8002","2aaa800000006aaa"]],[30,32,2,1,["ffffffff00000000","ffffffff"]],[31,64,33,32,["200000001","10000000100000000","8000000080000000","4000000040000000","2000000020000000","1000000010000000","800000008000000","400000004000000","200000002000000","100000001000000","80000000800000","40000000400000","20000000200000","10000000100000","8000000080000","4000000040000","2000000020000","1000000010000","800000008000","400000004000","200000002000","100000001000","80000000800","40000000400","20000000200","10000000100","8000000080","4000000040","2000000020","1000000010","800000008","400000004","20000000000000002"]]];
const p=10007,mod=x=>((x%p)+p)%p;
function inv(x){let n=p-2,y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;}
function rank(M){
 M=M.map(v=>v.slice());let r=0;
 for(let j=0;j<(M[0]?.length??0)&&r<M.length;j++){
  let k=r;while(k<M.length&&!M[k][j])k++;if(k===M.length)continue;
  [M[k],M[r]]=[M[r],M[k]];let z=inv(M[r][j]);
  for(let i=r+1;i<M.length;i++)if(M[i][j]){
   let q=M[i][j]*z%p;for(let h=j;h<M[i].length;h++)M[i][h]=mod(M[i][h]-q*M[r][h]);
  }r++;
 }return r;
}
function C(d){
 const n=2*d+2,t=d,D=v=>v.slice(1).map((x,i)=>x-v[i]);
 let v=Array(n).fill(0);v[t]=1;v[t+1]=-1;
 let M=Array.from({length:n},(_,i)=>Array.from({length:n+1},(_,j)=>j===i?-1:j===i+1?1:0));
 for(let i=0;i<d;i++){
  const u=D(v),sg=u.map(x=>i===d-1?1:x<0?-1:1);
  v=u.map((x,j)=>x*sg[j]);
  M=M.slice(1).map((row,j)=>row.map((x,h)=>mod((x-M[j][h])*sg[j])));
 }
 return M.filter((_,i)=>v[i]).map(row=>row.flatMap((x,i)=>i===t+1?[x,x]:[mod(2*x)]));
}
let sets=0;
for(const [d,R,a,b,M] of certificates){
 const A=C(d),n=2*d+4,s=n-R,cnt=Array(n).fill(0);
 if(A.length!==s||rank(A)!==s||M.length!==a||a*R!==b*n)throw Error('dimensions');
 for(const h of M){
  const mask=BigInt('0x'+h);
  if(mask>>BigInt(n))throw Error('mask width');
  const T=[];for(let j=0;j<n;j++)if((mask>>BigInt(j))&1n)T.push(j);else cnt[j]++;
  if(T.length!==s||rank(A.map(row=>T.map(j=>row[j])))!==s)throw Error([d,h]);
  sets++;
 }
 if(cnt.some(x=>x!==b))throw Error('multiplicity');
}
console.log({depths:certificates.length,sets});
```
