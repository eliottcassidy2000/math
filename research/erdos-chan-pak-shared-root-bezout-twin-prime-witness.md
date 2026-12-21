# Bézout cancellation for rooted tournament counts

**Result.** Two explicit 17-vertex tournaments with identical marked continuation data have exactly 4,684,487 and 4,684,489 Hamilton paths, respectively. Both counts are prime. This is an instance of exact gap control, not a claim that this family realizes arbitrary primes or proves Chan–Pak.

## Rooted composition and difference transport

Use the serial-root construction in [Hadamard's note](./hadamard-chan-pak-serial-carry-and-prime151.md). Identify the roots of two rooted tournaments A and B; direct every nonroot A–B arc from A to B. Write H for the ordinary path count, I and O for counts after relaxing all arcs into or out of the root (respectively), W for relaxing both, E and S for paths ending or starting at the root, and P for paths after deleting it. The six carries are (I,O,W,E,S,P).

The four cases, according as some A nonroot follows the root and some B nonroot precedes it, give
$
H=(H_A-E_A)P_B+E_AS_B+P_A(H_B-S_B)+(I_A-P_A)(O_B-P_B).
$
In the fourth case, all B before the root must have a nonempty B predecessor ending into the root, and all A after it must have a nonempty A successor leaving the root. The two path fragments on each side may concatenate across the shores because all cross arcs are forward. The A endpoint before the root and the B start after it are unrestricted, giving the factors shown. The other three terms are the cases (yes,no), (no,no), (no,yes). The relaxed counts satisfy
$
I=P_AI_B+(I_A-P_A)W_B,\quad O=O_AP_B+(O_B-P_B)W_A,\quad W=W_AW_B.
$
For example, for I group the cases into the empty/nonempty A fragment after the root; when it is nonempty the B split is unrestricted in both directions at the cut. The formula for O follows by reversing all arcs and swapping shores. For W, choose the independent split paths in both shores. The endpoint/deletion carries are `E=P_A E_B, S=S_A P_B, P=P_A P_B`, by the ordinal sum of the remaining shores. Thus replacing boards with equal six carries leaves all six joined carries invariant.

If the two alternative counts in A differ by 2k and the two in B by 2l, the opposite choices differ by 2(qk−pl) where p=P_A and q=P_B. Join maps retain the marked data even when the unmarked counts differ. The sharp test for this four-choice cancellation is `|qk−pl|=1`. Here k=1,l=4,p=161,q=645: `645−4·161=1`.

## Window widening, conditional on the input windows

Suppose equal-carry families on the two shores give all odd heights in windows of r+1 and s+1 counts. For coprime p,q, the normalized output set (subtract the baseline then divide by 2) is the bounded sumset `{qi+pj : 0≤i≤r, 0≤j≤s}`. If r≥p−1 and s≥q−1, it contains every integer from c=(p−1)(q−1) to qr+ps−c.

Indeed choose i₀ in [0,p−1] matching the target t mod p, and j₀=(t−qi₀)/p. If j₀<0 then t≤q(p−1)−p=c−1. If j₀>s, use shifts (i,j)→(i+p,j−q) until j≤s. Then j≥s−q+1≥0. If the resulting i>r, then t≥q(r+1)+p(s−q+1)=qr+ps−c+1, a contradiction. The two ends of the stated interval are sharp as a central guarantee by the ordinary two-generator Frobenius gap and reflection (when p,q>1). See also [Euclid's modular cap](./euclid-chan-pak-shared-root-composition-and-crt-window-obstruction.md): in particular when an input omits residues mod its own deletion count, that input limits consecutive output length.

Deletion count 1 does not offer a nontrivial shortcut. A tournament with exactly one Hamilton path must be transitive: any directed triangle has three Hamilton paths, each extendable by standard insertion of missing vertices, keeping its relative order. For the unique linear order of the n deletion vertices (index j from 0), I=1+Σ 2^(n−1−j) over root out-neighbors j. The root may end the path (one choice), or the first vertex following it determines an arbitrary subset of later vertices for that suffix. Since W=2^n records n, I and W recover the whole rooted board; no equal-carry alternative with different H exists at P=1.

## Explicit certificate

Write each shore as (deletion size, reverse-arc mask in lexicographic pair order, root-out mask), with bits numbered from the least significant bit. The rows below give the independent Hamilton counts and common carries.

| Shore | Code triple | H | (I,O,W,E,S,P) |
|---|---|---:|---|
| A₀ | (8,91733630,36) | 715 | (842,2423,3104,126,35,161) |
| A₁ | (8,91733630,66) | 717 | (842,2423,3104,126,35,161) |
| B₀ | (8,18274674,5) | 2033 | (2510,6491,8784,460,147,645) |
| B₁ | (8,18790762,9) | 2041 | (2510,6491,8784,460,147,645) |

A₀→B₁ gives 4,684,487; A₁→B₀ gives 4,684,489. The replay below independently counts both full joined tournaments by subset DP and verifies primality by trial division. Numbers are exactly representable here: even 17! is below 2^53.

```js
function hp(rows){
const n=rows.length, full=(1<<n)-1, dp=new Float64Array((full+1)*n);
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
for(let m=1;m<=full;m++)for(let i=0;i<n;i++)if(dp[m*n+i])for(let b=rows[i]&~m;b;b&=b-1){const k=b&-b,j=31-Math.clz32(k);dp[(m|k)*n+j]+=dp[m*n+i];}
return dp.slice(full*n).reduce((a,b)=>a+b,0);
}
function board(a,b){
const [n,c,u]=a,[m,d,v]=b,R=Array(n+m+1).fill(0);
function arc(i,j){R[i]|=1<<j;}
function add(s,size,code,mask){let k=0;for(let i=0;i<size;i++){if((mask>>i)&1)arc(0,s+i);else arc(s+i,0);for(let j=i+1;j<size;j++,k++){if((code>>k)&1)arc(s+j,s+i);else arc(s+i,s+j);}}}
add(1,n,c,u);add(n+1,m,d,v);
for(let i=1;i<=n;i++)for(let j=n+1;j<=n+m;j++)arc(i,j);
return R;
}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
const A=[[8,91733630,36],[8,91733630,66]];
const B=[[8,18274674,5],[8,18790762,9]];
function carries(v){
  const r=board(v,[0,0,0]), n=r.length, all=(1<<n)-1;
  const ri=r.map((x,j)=>j?x|1:x);
  const ro=r.map((x,j)=>j?x:all^1);
  const rw=ri.map((x,j)=>j?x:all^1);
  const end=r.map((x,j)=>j?x:0);
  const start=r.map((x,j)=>j?x&~1:x);
  return [hp(r),hp(ri),hp(ro),hp(rw),hp(end),hp(start),hp(r.slice(1).map(x=>x>>1))];
}
console.log([...A,...B].map(carries));
for(const [a,b] of [[A[0],B[1]],[A[1],B[0]]]){
 const h=hp(board(a,b));console.log(h,prime(h));
}
```

The new common deletion count is 103,845. The observed seed windows are far shorter than the sufficient widths in the widening lemma. The next constructive task is a different operation that can return a large window with smaller deletion scale, or occupy multiple residue classes without keeping that deletion count fixed.
