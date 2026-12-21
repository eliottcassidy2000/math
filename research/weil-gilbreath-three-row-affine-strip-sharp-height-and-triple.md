# A sharp width and a three-cell height law for literal Gilbreath differences

[Hardy's two-shore collapse](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md) makes the binary normalized model exact below its second row. The next question is what survives on **arbitrary real offsets in an affine strip**, including the actual prime rows. If a local input stays within vertical width W of an affine background, then every depth-three cell is at most **3W/2**, and in every three consecutive depth-three cells at least one is at most **W**. Both constants are attained on actual consecutive prime blocks when W is their best affine-strip width. There is no assumption that a typical or distant prime block has small W.

## Four inputs: exact height 3W/2

After subtracting a common affine slope, write the four residuals a,b,c,e in [0,W]. The actual input row is increasing, so the first absolute difference removes the affine slope at the second step. Put A=|a−2b+c| and B=|b−2c+e|. Reverse the window if necessary to put A>=B, and complement residuals if necessary to put A=a−2b+c. Then
```
A−B <= a−2b+c,
A−B <= a+e−b−c.
```
Averaging gives A−B <= (2a+e−3b)/2 <= 3W/2. Equality forces a=e=W,b=0,c=W/2 up to reversal and complement. Quantitatively, within ε of equality these oriented variables satisfy 2(W−a)+(W−e)+3b<=2ε; c is within ε of W/2. On integer residuals the floor of 3W/2 is reached by [W,0,floor(W/2),2floor(W/2)]. In real width W the period-three residual tape [0,W/2,W] gives a second row [0,3W/2,3W/2] up to shift. Every later row is its shifted repetition, so the same bound on individual heights cannot improve with depth for the real strip model (nor for even integer W).

For binary residual width one this forces row three to be binary, and from then on absolute differences are XOR. This explains why the depth-two height ambiguity in the [two-shore preimage law](https://github.com/eliottcassidy2000/math/blob/fc7244ef482d990135df7d1a2593d13e237f9638/research/weil-gilbreath-two-shore-literal-runs-all-depths.md) does not persist.

## Six inputs: an exact restriction on high runs in row three

Four consecutive row-two values are in [0,2W]. If all three adjacent absolute differences were >W, the four row-two cells would alternate above and below W. There is therefore an interior high cell A exceeding **both** neighboring cells B,C by >W. Orient its raw triplet by complement as A=a−2b+c, and call the outer neighbors of that triplet t and u. Their second-row cells satisfy B=|t−2a+b|>=2a−b−W and C=|b−2c+u|>=2c−b−W. Hence
```
(A−B)+(A−C) <= 2W−2b <= 2W,
```
a contradiction. The raw residuals [0,0,0,W,0,0] attain a three-cell run of height W. The >W run length bound 2 is also sharp, by the period-three example. This is a third-row law, not a claim that triples stay excluded at every later row.

## Prime-strip certificate without choosing a slope

For a finite increasing input p_i let s_ij=(p_j−p_i)/(j−i). Its optimal width after subtracting a slope is exactly
```
 W_* = max over pairs (i<j),(k<l)
       |s_ij−s_kl| / (1/(j−i)+1/(l−k)).
```
Indeed a slope M obeys width<=W iff all intervals [s_ij−W/(j−i),s_ij+W/(j−i)] contain M. Their pairwise intersection condition is the displayed maximum. This uses only exact two-prime spans, with their indices retained; projected gap histograms cannot replace them.

* The consecutive primes (47,53,59,61) give W_*=8/3 and depth-three height 4 in unnormalized prime units. Divide each by two in normalized units.
* The consecutive primes (233,239,241,251,257,263) give W_*=4 and exactly (4,4,4) at depth three, again in unnormalized units.

The replay checks all four- and six-prime windows among the 9,591 odd primes below 100,000 by an exact sieve, and counts 789 and 31 respective nonzero saturators for the indicated bounds. No conjectural prime realization is used for these examples.

## Archive links

* [Littlewood's literal 4096-word census](https://github.com/eliottcassidy2000/math/blob/06a947060f805125e0eed866cedb9e91a7e95e9d/research/littlewood-gilbreath-exact-binary-full-shift-and-4096-prime-words.md) addresses *occurrence* at depth 32; this new theorem is a local exclusion and equality test at depth 3, not a restriction on parity at depth 32.
* The [four consecutive terminal probes](https://github.com/eliottcassidy2000/math/blob/765d52b045cc9e72c3211d043621e2fe5add0cdd/research/hadamard-chan-pak-terminal-four-consecutive-probes.md) also cancel an affine part on four inputs to isolate a marked second interaction. The tournament calibration is linear in its terminal register; the absolute-value crease here gives two inequalities instead.
* The [neighboring two-center splice](https://github.com/eliottcassidy2000/math/blob/91f00ae976fa72eb69f52326767d41d34a581f78/research/lagrange-gilbreath-two-centers-depth-two-smith-splice.md) retains amplitudes beyond parity, as does this affine-strip width. In particular the >W cap cannot be read from a Rule 90 shadow alone.

```js
function scan(){
const M=100000,C=new Uint8Array(M),P=[];
for(let n=2;n<M;n++)if(!C[n]){if(n>2)P.push(n);for(let k=n*n;k<M;k+=n)C[k]=1;}
function fit(a){
 const pairs=[];
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)pairs.push([a[j]-a[i],j-i]);
 let w=[0,1];
 for(const [x,b] of pairs)for(const [y,d] of pairs){let u=Math.abs(x*d-y*b),v=b+d;
  if(u*w[1]>w[0]*v)w=[u,v];
 }
 return w;
}
const states=[];
for(let L of [4,6]){
 let examples=[],count=0;
 for(let i=0;i+L<=P.length;i++){
  let a=P.slice(i,i+L), W=fit(a), row=a;
  for(let d=0;d<3;d++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
  const z=Math.min(...row);
  if(L===4 ? 2*z*W[1]>3*W[0] : z*W[1]>W[0])throw Error("bound");
  if(z>0&&(L===4?2*z*W[1]===3*W[0]:z*W[1]===W[0])){
   count++;if(examples.length<4)examples.push([a,row,W]);
  }
 }
 states.push([L,count,examples]);
}
return [P.length,states];}
const [P,Z]=scan();
if(P!==9591||Z[0][1]!==789||Z[1][1]!==31)throw Error("replay");
console.log(Z);
```
