# Ferrers spine flips have a sharp height-window count

December 11, 2026. Use the [adjacent cross-rail one-arc law](gauss_ferrers_adjacent_arc_gradient_exact_target_20261211.md). Let \(N(X,D)\) count **distinct unordered Hamiltonian-height pairs** from such a flip between strong tournaments, with both heights at most \(X\) and positive difference at most \(2D\). All board sizes are allowed. For \(1\le D\le X\),
\[
 N(X,D)\asymp
 \begin{cases}
 D^2,&D\le\sqrt X,\\
 X\bigl(1+\log(D/\sqrt X)\bigr),&D\ge\sqrt X .
 \end{cases}
\]
In the growing-logarithm regime \(D/\sqrt X\to\infty\), the constant is exact:
\[
 N(X,D)\sim \tfrac14 X \log(D/\sqrt X).
\]
This complements the [apex-contact reversal law](https://github.com/eliottcassidy2000/math/commit/d83754f5728af56bde9d5f030f2183dab0c79095), whose small-gap regime is instead \(D\sqrt X\). The distinction is which physical arc is reversed: two rail vertices here, one apex contact there.

## Height geometry and exact inverse

For a half-jump \(q\), put \(K=q-1\), \(A=2u+\epsilon,\ B=2v+\eta,\ u+v=K\), with both binary flank values positive for strongness. By converse reversal, assume \(u\le v\). From the exact formula the start is
\[
 H_0=4AB+A+B+\epsilon+\eta-1+h(A)+h(B),
\]
where \(h(a)\) is the one-apex word height on the binary word of \(a\), and \(1\le h(a)\le a+1\). Its opposite flank uses reversal followed by complement, which preserves its height. In particular
\[
 16u(K-u)\le H_0\le16u(K-u)+O(q).
\]
A fixed \(q\) can therefore never have an unbounded starting height in this construction. Given \(H_0,q\), invert the parabola on \(u\le K/2\): the interval \(H_0-O(q)\le16u(K-u)\le H_0\) confines \((K/2-u)^2\) to an interval of length \(O(q)\). There are only \(O(1+\sqrt q)\) candidate integers \(u\), even at the vertex. Try the four low-bit options and test the literal height; this is an exact finite inverse without scanning rail length. In the tails, where \(|K-2u|\gg q\), there are only \(O(1)\) candidates.

## Count by the half-jump

Since \(u\le v\), \(H_0\ge8uK\); there are at most \(O(\min(q,1+X/q))\) candidate pairs per \(q\), and \(q\le X/2\). For the lower bound take \(\epsilon=\eta=0\), \(q\le X/32\), and \(1\le u\le\min(K/4,X/(32q))\). Both heights are at most \(X\) for sufficiently large \(X\), using \(h(A)+h(B)\le A+B+2\). On this range the selected heights are distinct because the increments of \(16u(K-u)\) exceed the full \(2K\) possible variation of \(h(A)+h(B)\). Different \(q\)'s already have different gaps. Summing the two estimates gives the stated order laws; bounded positive \(D\) is handled by the strong \(q=1\) example.

## Resolve the coefficient in the wide window

Take \(q\in[K_0\sqrt X,X/K_0]\) with \(K_0\to\infty\). Any passing pair has \(A=O(X/q)=o(q)\) and \(B=2q+O(A+1)\); hence
\[
 H_0+2q=8qA+O(q+A^2).
\]
Consequently the number of positive \(A\)'s passing for each \(\eta\) is \((1+o(1))X/(8q)\), uniformly there. These give distinct heights for both \(\eta\)'s combined. Indeed increasing \(A\) by one reduces the possible \(B\) by at most three, so increases the product term by \((8-o(1))q\), whereas all the other terms together can decrease by at most \((2+o(1))q\). For a fixed \(A\), switching \(\eta\) from 0 to 1 changes the height by
\[
 4A-v-(v\bmod2)+2,
\]
which is negative in this window. Here \(h(2v)=h(v)+v+(v\bmod2)\) and \(h(2v+1)=h(v)\), just appending \(R\) or the inert trailing \(L\) to the word. There are therefore \((1+o(1))X/(4q)\) distinct pairs per \(q\).

Choose \(K_0\) growing so slowly that \(\log K_0=o(\log(D/\sqrt X))\). The preceding big-O count shows that dropping \(q<K_0\sqrt X\) or \(q>X/K_0\) loses only \(O(X(1+\log K_0))\). Sum the uniform per-\(q\) asymptotic harmonically over the retained interval. This gives the coefficient \(1/4\) with neither multiplicity from rail padding nor overlap between different gaps.

## Reproducible numerical diagnostic

```js
function cap(X,D){
 const h=new Int32Array(2*X+2);
 h[0]=1;
 for(let b=1;b<h.length;b++){
   const v=b>>1;h[b]=h[v]+(b%2===0?v+v%2:0);
 }
 let all=0;
 for(let q=1;q<=Math.min(D,(X-1)>>1);q++){
   const K=q-1,H=new Set();
   for(let u=0;u<=Math.floor(K/2);u++){
      if(16*u*(K-u)+2*q>X)break;
      for(let e=0;e<2;e++)for(let b=0;b<2;b++){
        const A=2*u+e,B=2*(K-u)+b;
        if(!A||!B)continue;
        const h0=h[A]+h[B]+4*A*B+A+B+e+b-1;
        if(h0+2*q<=X)H.add(h0);
      }
   }
   all+=H.size;
 }
 return all;
}
for(const X of [4096,16384,65536,262144]){
 const C=cap(X,X);
 console.log({X,C,ratio:2*C/(X*Math.log(X))});
}
```
