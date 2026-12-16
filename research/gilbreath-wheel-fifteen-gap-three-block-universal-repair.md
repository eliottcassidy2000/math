# Four-gap seams are not optimal: a one-fifth universal wheel repair bound

[Gauss's universal wheel theorem](https://github.com/eliottcassidy2000/math/blob/4705bc47b4b98f428cff0f3b64aa6ebf5c7ad8ad/research/gilbreath-wheel-universal-sparse-defect-repair.md) uses runs of at most four half-gaps so each prime p≥5 leaves a choice of starting gap. It yields at most about one repair per four gaps. Allowing the prime-5 state to select a *shared* seam pattern improves this to one per five. This concerns admissible tapes, not a claim about actual consecutive primes.

**Theorem.** For every eligible n-letter word on {1,2} (no constant triple) and either c=1 or c=2, there is an all-prime-admissible tape with at most ceil((n−1)/5) larger half-gap differences. More precisely, write n−1=15q+r, 0≤r<15. The number of blocks is at most

    3q                       if r=0,
    3q + min(3, ceil(r/4))   if 1≤r<15.

The number of defects is the number of nonempty blocks minus one. The already known lower bound floor((n−2)/10) remains in force.

## A finite lemma at prime 5

Given any 15-gap eligible sequence and any nonzero starting residue x in F_5, one can choose at most three consecutive blocks of length at most six, and choose their initial gap residues, so all vertices remain nonzero modulo 5. The block boundaries, once chosen here, are used unchanged at every other prime.

For c=1 the required successive gap increments are +1 at a triple with two 2s and −1 at a triple with two 1s, by taking the second difference of the letter sequence modulo 3. For c=2 multiply these signed increments by −2 and rescale the F_5 test. So it suffices to check the c=1 signed sequences and all four nonzero first residues. There are 3,194 eligible 16-letter words and 3,068 distinct increment words. For each, the following certificate enumerates just the five possible starting residues of each block, and uses the actual endpoint state, not a separately chosen endpoint for each block.

```js
const mod5=x=>(x%5+5)%5, words=new Set();
let eligible=0;
for(let bits=0;bits<65536;bits++){
 const s=[];
 for(let i=0;i<14;i++){
  const u=(bits>>i&1)+(bits>>(i+1)&1)+(bits>>(i+2)&1);
  if(u===0||u===3)break;
  s.push(u===2?"+":"-");
 }
 if(s.length===14){eligible++;words.add(s.join(""));}
}
if(eligible!==3194||words.size!==3068)throw Error("word census");
for(const s of words){
 const a=[0];for(const c of s)a.push(a.at(-1)+(c==="+"?1:-1));
 const T=Array.from({length:15},(_,i)=>Array.from(
  {length:Math.min(6,15-i)},(_,b)=>Array.from({length:5},(_,x)=>{
    if(!x)return 0;
    let mask=0;
    for(let y=0;y<5;y++){
      let z=x,ok=true;
      for(let j=i;j<=i+b;j++){
        z=mod5(z+2*(y+a[j]-a[i]));
        if(!z){ok=false;break;}
      }
      if(ok)mask|=1<<z;
    }
    return mask;
  })));
 for(let start=1;start<5;start++){
  const R=Array.from({length:4},()=>new Uint8Array(16));R[0][0]=1<<start;
  for(let k=0;k<3;k++)for(let i=0;i<15;i++)if(R[k][i])
    for(let b=0;b<T[i].length;b++)for(let x=1;x<5;x++)
      if((R[k][i]>>x)&1)R[k+1][i+b+1]|=T[i][b][x];
  if(!(R[1][15]|R[2][15]|R[3][15]))throw Error([s,start]);
 }
}
```

This lemma is an exact finite dynamic program, not a claim that a single fixed split works for all words.

## Lift the fixed seam list to all primes

Concatenate the 15-gap windows, passing the chosen prime-5 endpoint to the next window. For a short tail either use ordinary blocks of at most four or extend its letter word up to 16 letters (always possible with no constant triple), apply the finite lemma, and then truncate. This realizes the stated block count and every block has length at most six.

For any p≥7, one block can be realized from any nonzero starting point, since for 1≤i≤6 its i-th next vertex excludes just one gap residue. A union of at most six excluded residues never fills F_p. At 3 use the prescribed letter residues, at 2 choose an odd starting point. Track only primes ≤n, as larger primes have more residues than offsets. CRT for the starting position and for each block's initial gap then works as in the earlier four-gap proof. At every seam, add a multiple of the common wheel to the next block's gap phase to give the required sign and magnitude greater than c; inside a block the unit magnitude is unchanged. Finally translate all gaps by one common large wheel multiple to make them positive.

The word-dependent seam positions are fixed before any prime other than 5 is handled. This is what makes CRT glue the physical finite tape rather than a family of differently cut words.

## Sharper windows: 21 gaps in four blocks and 27 gaps in five blocks

The same exact state test actually handles 21 eligible gaps in four blocks of length at most six, from every nonzero initial residue mod 5. This lowers the universal bound to

    4 floor((n−1)/21) + min(4, ceil(((n−1) mod 21)/4)) − 1

defects. Concatenate 21-gap windows and take either the direct length-four packing or a truncated extension for the tail. The asymptotic upper coefficient is 4/21. The scan found 56,804 distinct increment words. The proof code below precomputes the exact transition of each block and each subset of its possible initial residues. Pruning a partial split when even filling every remaining block with six gaps cannot reach the endpoint is only a speed improvement. For 22 gaps four such blocks are **not** universal from a fixed nonzero start: the eligible word 11221211221121121121121 fails from x=1. This counterexample concerns this finite-window lemma, not the ultimate density of repairs with unrestricted block lengths.

The next verified window improves the rate further: **27 eligible gaps always fit in five blocks of length at most six**, from any nonzero initial residue mod 5. The exact test checked 1,026,412 different increment words. The resulting ceiling is 5 floor((n−1)/27)+min(5,ceil(((n−1) mod 27)/4))−1 defects, hence asymptotic coefficient 5/27. A window of 28 gaps with five such blocks does fail: 11212121221121221121211212121 from x=2.

```js
function search(n,K){
const cap=6,T=[];
for(let b=1;b<=cap;b++){T[b]=[];for(let v=0;v<1<<(b-1);v++){let d=[0];for(let i=0;i<b-1;i++)d.push(d.at(-1)+(v>>i&1?1:-1));let A=new Uint8Array(32);for(let x=1;x<=4;x++){let mask=0;for(let y=0;y<5;y++){let z=x,ok=true;for(const a of d){z=((z+2*(y+a))%5+5)%5;if(!z){ok=false;break;}}if(ok)mask|=1<<z;}A[1<<x]=mask;}for(let m=1;m<32;m++)if(m&(m-1))A[m]=A[m&-m]|A[m&(m-1)];T[b][v]=A;}}
let failure=null,cnt=0,seen=new Set;const k0=n+1;
function check(w){let v=0;for(let j=0;j<n-1;j++)if(((w>>j&1)+(w>>(j+1)&1)+(w>>(j+2)&1))===2)v|=1<<j;if(seen.has(v))return;seen.add(v);cnt++;
const dp0=new Uint8Array(n+1),dp1=new Uint8Array(n+1);
for(let x=1;x<5;x++){dp0.fill(0);dp0[0]=1<<x;let D=dp0,E=dp1;let ok=false;for(let k=1;k<=K;k++){E.fill(0);for(let i=Math.max(0,n-(K-k+1)*6);i<n;i++)if(D[i])for(let b=Math.max(1,n-i-(K-k)*6);b<=Math.min(n-i,6);b++)E[i+b]|=T[b][(v>>i)&((1<<(b-1))-1)][D[i]];if(E[n]){ok=true;break;}[D,E]=[E,D];}
if(!ok){failure={word:Array.from({length:k0},(_,i)=>1+(w>>i&1)).join(""),x};return;}}
}
function gen(w,len){if(failure)return;if(len===k0){check(w);return;}for(let b=0;b<=1;b++)if(len<2||!((w>>(len-2)&1)===(w>>(len-1)&1)&&(w>>(len-1)&1)===b))gen(w|b<<len,len+1);}
gen(0,0);return {n,K,cnt,failure};}
const good=search(21,4);
if(good.failure || good.cnt!==56804)throw Error(JSON.stringify(good));
const bad=search(22,4);
if(!bad.failure)throw Error("expected failed longer window");
const good27=search(27,5);
if(good27.failure || good27.cnt!==1026412)throw Error(JSON.stringify(good27));
if(!search(28,5).failure)throw Error("expected a 28-gap obstruction");
```
