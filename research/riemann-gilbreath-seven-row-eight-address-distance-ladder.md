# Exact distance budgets on the seven-row named startup packet

Fix [Cauchy's eight named addresses in the seven-row, five-site model](https://github.com/eliottcassidy2000/math/blob/00b7754e1d73674c01983923057006a5248f39bf/research/cauchy-gilbreath-seven-rows-eight-bit-packet-exact-rank.md). The input may already have lost one primality test. Holding the source residues and first seven color rows exact, the optimal extra XOR reports on these eight addresses are:

| Required separation | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|
| Reports | 5 | 6 | **9** | **10** | **13** | **14** |

For example, nine reports tolerate two flagged color erasures or one wrong color report, in addition to the one missing primality test. Thirteen tolerate four flagged color erasures or two wrong color reports, again with the primality erasure. These costs are on the fixed physical bank and startup verifier; no lower bound is claimed for other addresses or other ways of certifying the finite panel.

## Lower bound: a five-dimensional subspace, not just a five-report clean optimum

In the eight-bit vectors, indexed A through H from least to most significant, the nonzero elements of the span of `1,4,8,48,128` all occur among the 150 forbidden discrepancies. Therefore every distance-d packet must map that span to a binary linear code of dimension five and minimum distance at least d. For d=3, length eight is impossible by sphere packing: 32×9>256. Five independent clean outputs exist by Cauchy's packet. Composing those outputs with a binary [9,5,3] code gives nine reports, since the five-bit output of each forbidden vector is nonzero. The same composition gives thirteen for d=5 using the generator columns in the replay.

Here a length-12 dimension-five code of distance at least five is impossible. If its minimum were at least six, its average nonzero weight is at most 192/31<7, so it contains a weight-six word. Deleting its support gives a dimension-four binary residual of length six and distance at least three, contradicting sphere packing. If there is a weight-five word, deleting its support yields a dimension-four length-seven distance-three code. Its parity check has seven distinct nonzero three-bit columns, hence it is the ordinary Hamming code up to coordinate order. Each of four basis lifts can be normalized by adding the weight-five word so that its fifth deleted coordinate is zero. Exhaust the resulting 16⁴ choices. For each of the fifteen nonzero residual words, both lifts must have total weight at least five. The replay finds none, so thirteen is sharp. Lengths below twelve are excluded by padding.

Odd-to-even extension is exact: append the XOR of all reports for sufficiency, or puncture any report for the reverse inequality. This gives the adjacent budgets 6, 10 and 14.

## Replay

Append after Cauchy's published verifier, which supplies `Pbad`, `proj`, and `R` for the fixed five clean reports.

```js
{
 const wt=x=>x.toString(2).replaceAll("0","").length;
 let W=[0];for(const x of [1,4,8,48,128])W=W.concat(W.map(y=>x^y));
 if(W.length!==32||new Set(W).size!==32||W.slice(1).some(x=>!Pbad.has(x)))throw Error("missing flat");
 if(proj.some(x=>!R.some(r=>wt(r&x)&1)))throw Error("invalid clean packet");
 const small=Array.from({length:5},(_,j)=>1<<j).concat(
   Array.from({length:4},(_,j)=>[3,5,6,7,9].reduce((m,x,i)=>m|(((x>>j)&1)<<i),0)));
 const big=[20,6,5,9,16,12,27,8,23,22,26,24,25];
 for(const [cols,d] of [[small,3],[big,5]])for(let x=1;x<32;x++)
   if(cols.reduce((n,y)=>n+(wt(x&y)&1),0)<d)throw Error("short code is invalid");
 const hb=[7,25,42,75];let H=[0];for(const b of hb)H=H.concat(H.map(x=>x^b));
 const synd=x=>{let y=0;for(let i=0;i<7;i++)if(x>>i&1)y^=i+1;return y;};
 if(new Set(H).size!==16||H.some(synd))throw Error("wrong residual code");
 function lift(k,L){
  if(k===4)return true;
  for(let z=0;z<16;z++){
   const U=L.map(x=>x^z);
   if(U.every((u,i)=>Math.min(wt(u),5-wt(u))+wt(H[i+(1<<k)])>=5) && lift(k+1,L.concat(U)))return true;
  }
  return false;
 }
 if(lift(0,[0]))throw Error("unexpected length-12 lift");
}
```
