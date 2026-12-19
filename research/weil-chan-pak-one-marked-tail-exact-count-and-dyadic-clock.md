# One marked tail gives an exact word count and every dyadic residue

Start from an ordered transitive prefix of length n≥2 and one last vertex x. A binary word w marks the arcs to reverse: w_i=1 means x→i, w_i=0 means i→x. The board is strong exactly when the first and last bits are 1 and 0: these make a spanning cycle, while a wrong first or last bit gives a universal source or sink. Thus the geometry extends the [shared-tail two-reversal family](https://github.com/eliottcassidy2000/math/blob/c34c7d1b52dc7de9d01eff767052b6b530c7d26d/research/littlewood-chan-pak-two-reversals-exact-prime-seven-mod-eight.md) to any number of reversed arcs at the same tail.

The exact full count is

    H(w) = 1 + Σ_{i<j, w_i=1,w_j=0} (2^(j−i−1) + [j=i+1]).

It can be computed by reading each 0 as “add the accumulated binary prefix, plus one if the previous bit is 1.” Start H=1 and update the prefix for every bit. In the proof, all cycles use x, so there are no disjoint nontrivial cycles. The [Grinberg–Stanley expansion](https://arxiv.org/html/2307.05569#S7) is exactly 1 plus twice the number of odd cycles. For an exit i and reentry j, an even-cardinality subset of the intervening vertices determines an odd cycle, in its unique increasing order. Twice the number of such subsets is 2^(j−i−1) if the interval is nonempty, and 2 if i,j are adjacent.

## A smaller residue clock

For w=(10)^k each zero at position 2j contributes (4^j+2)/3. Summing gives

    H_k = (4^(k+1)+6k+5)/9.

For s≥1 and k≥ceil(s/2), the first term in the numerator vanishes mod 2^s, leaving an affine function of k with slope 2/3 in 2-adic notation. Thus the full count runs through **every odd residue modulo 2^s**, exactly once per period 2^(s−1), after that threshold. This is a one-tail construction, separate from the [nested self-converse clock](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md): no claim that these boards have its converse symmetry or fold. The exact counts still grow exponentially in k.

## Exact prime receipts

The word 101010 gives exactly 31 paths on seven vertices with three backwards arcs. The three words 10010100, 10110010 and 11010110 each give 127 paths on nine vertices, with three, four and five backwards arcs respectively. These lists are all-order lists **of the strong one-tail words**: the endpoints alone give H≥1+2^(n−2), bounding n≤6 for 31 and n≤8 for 127. This is not a claim that each word gives a different unmarked isomorphism type or a classification of all boards.

The 255 labelled word checks through prefix length nine use a separate full-tour subset DP.
```js

function graph(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(mask>>k++&1);a[j][i]=!a[i][j]}return a}
function h(a){const n=a.length,N=1<<n,d=new Int32Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice((N-1)*n).reduce((x,y)=>x+y)}
function P(a){const n=a.length,out=[];function rec(l,m){if(l.length===n){out.push(l);return}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...l,i],m|1<<i)}rec([],0);return out}
function reachable(a,u){const s=new Set([u]);for(const i of s)for(let j=0;j<a.length;j++)if(a[i][j])s.add(j);return s.size}
function double(a,u){const n=a.length;return Array.from({length:2*n+1},(_,i)=>Array.from({length:2*n+1},(_,j)=>i===j?false:i<n&&j<n?a[i][j]:i>n&&j>n?a[j-n-1][i-n-1]:i===u&&j===u+n+1?false:i===u+n+1&&j===u?true:i<j))}
function valid(a,l){return l.every((x,k)=>!k||a[l[k-1]][x])}

function fast(w){let h=1,A=0,last=0;for(const bit of w){const b=Number(bit);if(!b)h+=A+last;A=2*A+b;last=b}return h}
function board(w){const n=w.length;return Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>i<n&&j<n?i<j:i===j?false:i===n?w[j]==="1":w[i]==="0"))}
const found={31:[],127:[]};let checks=0;
for(let n=2;n<=9;n++)for(let w=1<<(n-1);w<1<<n;w+=2){
 const s=w.toString(2),p=fast(s);
 if(p!==h(board(s)))throw Error("counter");
 if(found[p])found[p].push(s);
 checks++;
}
if(checks!==255||String(found[31])!=="101010"||String(found[127])!=="10010100,10110010,11010110")throw Error("inventory");

```
