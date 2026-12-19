# One reversed mirror pair changes the full Hamilton count, not the folded count

For a nonempty tournament Q and marked vertex u, write H for its Hamiltonian-path count. Let K(u) count ordered partitions of a permutation into two directed paths P and R, where P may be empty and R starts at u. The split is forced by the position of u. Equivalently,
```
K(u) = sum over S containing u of H(Q on V\S) * H_start=u(Q on S),
H(empty)=1.
```

Take the ordered sum Q + {c} + Q^op, and let the involution swap corresponding vertices and fix c. Reverse exactly the arc between u in Q and its twin u' in Q^op. The resulting tournament T(u) is still self-converse. Its literal mirror-fixed path count is H, and its **full** Hamiltonian-path count is
```
H(T(u)) = H^2 + 2 K(u)^2.
```
It is strong exactly when u reaches every vertex of Q, i.e. when u lies in the initial strongly connected component.

## Why the fold misses the change

In a Hamiltonian path fixed by reversal followed by the mirror, c is in the middle. The two members of a mirror pair are an even distance apart, hence never adjacent. Thus no fixed path sees the reversed arc in either orientation. Before the edit, paths are simply two independent shore paths with c between them; for a fixed path the second shore is forced. Further, the owner tournament in [the folded reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md) is unchanged: only an arc internal to a pair was edited, and neither arc at c has changed.

## Exact full count

The old arc u→u' never appeared in an old Hamiltonian path because c separated the shores. Every new path therefore uses u'→u. Cut it there. Before the cut, the left-shore block (possibly empty) precedes the right-shore block ending at u'. After the cut, the left-shore block starting at u precedes the right-shore block (possibly empty). The two left blocks are a K(u) choice; the two right blocks, read backward and reflected, are another independent K(u) choice. There are exactly two slots for c, at either left/right seam. An empty exterior block just puts c at the beginning or end. All other insertions are forbidden by the ordered-sum arcs at c. This proves the formula.

All vertices reach c: every vertex of Q points to c, and every vertex on the other shore can reach u' and then c if u reaches all of Q. Similarly c reaches every vertex through the reverse arc and u. Necessity follows because only u'→u enters the first shore from outside it.

## Example and replay

Use Q on 0,1,2,3 with arcs 0→3, 1→0, 2→0, 2→1, 3→1, 3→2. Its five Hamilton paths give H=5. Then
```
u     K(u)    H(T(u))    mirror-fixed paths
0       5        75             5
1       6        97             5
2       9       187             5
3       7       123             5
```
All four are strong and share not just the fold count but the entire literal fixed-path set. The mark u changes the full count's primality. In particular, 97 is a prime strong witness, with no inference of full prime coverage. The ordinary unmarked tournament and the marked path split are different levels of the [founding atlas dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md).

An independent subset DP replay checks both counts and the strong criterion in all 285 labelled marked cases on Q of orders 1–4. In the fixed-count column the test explicitly enumerates each order and each first-half representative choice.
```js

function graph(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(mask>>k++&1);a[j][i]=!a[i][j]}return a}
function h(a){const n=a.length,N=1<<n,d=new Int32Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice((N-1)*n).reduce((x,y)=>x+y)}
function P(a){const n=a.length,out=[];function rec(l,m){if(l.length===n){out.push(l);return}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...l,i],m|1<<i)}rec([],0);return out}
function reachable(a,u){const s=new Set([u]);for(const i of s)for(let j=0;j<a.length;j++)if(a[i][j])s.add(j);return s.size}
function double(a,u){const n=a.length;return Array.from({length:2*n+1},(_,i)=>Array.from({length:2*n+1},(_,j)=>i===j?false:i<n&&j<n?a[i][j]:i>n&&j>n?a[j-n-1][i-n-1]:i===u&&j===u+n+1?false:i===u+n+1&&j===u?true:i<j))}
function valid(a,l){return l.every((x,k)=>!k||a[l[k-1]][x])}

let cases=0;
for(let n=1;n<=4;n++)for(let mask=0;mask<2**(n*(n-1)/2);mask++){
  const a=graph(n,mask), perms=P(a), H=h(a);
  for(let u=0;u<n;u++){
    const k=perms.filter(l=>{const j=l.indexOf(u);return valid(a,l.slice(0,j))&&valid(a,l.slice(j))}).length;
    const d=double(a,u);
    let M=0;
    for(let bits=0;bits<1<<n;bits++)for(const l of perms){
      const w=l.map(i=>i+(bits>>i&1)*(n+1));
      if(valid(d,[...w,n,...w.slice().reverse().map(i=>i<n?i+n+1:i-n-1)]))M++;
    }
    if(h(d)!==H*H+2*k*k||M!==H||(d.every((_,i)=>reachable(d,i)===d.length)!==(reachable(a,u)===n)))throw Error('replay');
    cases++;
  }
}
if(cases!==285)throw Error('case count');
```
