# Gilbreath: a longer exact strip census and a limit on modular certificates

Gilbreath's conjecture is open. [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) give a Cramér-model theorem and a deterministic inverse criterion, not a proof for the primes. Two different ways to attack the deterministic step are tested here: keeping the bounded integer state extends an exact control census, while keeping only fixed modular residues provably loses information needed at the left edge.

## A finite integer strip needs exactly \(2F\) inputs through width 11

On a width-\(F\) strip let
\[
 x_i(t+1)=|x_i(t)-x_{i+1}(t)|\quad (i<F),
 \qquad x_F(t+1)=|x_F(t)-u_t|,\quad u_t\in\{0,1\}.
\]
Let \(\ell(3,F)\) be the minimum length of a single input word that sends **every** initial state in \(\{0,1,2,3\}^F\) into the binary box. [The earlier Gilbreath-strip work](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8) established the bound \(2F\), equality for \(F\le4\), and posed equality at all widths. Exact subset-state breadth-first search extends the equality to **every \(1\le F\le11\)**. The displayed word \(10^{F-1}10^{F-1}\) attains the bound at each tested width.

Encode a row in base 4. For each control bit, the transition is a completely determined finite map. Carry only the set of reachable nonbinary rows. This is exact: the binary box is invariant, and equal nonbinary image sets have equal future nonbinary images. Thus repeated sets can be discarded without losing any shorter synchronizing word. Stop only when the *empty* nonbinary set first occurs. In particular this is not a random-input estimate, and it does not attempt to synchronize the surviving binary rows to one state. At widths 8, 9, 10, 11, the searches had respectively 6,817, 16,606, 38,333, 85,097 distinct nonempty image sets before the first success in lexicographic BFS order.

A useful negative control: at \(F=4\), if the starting test bank comprises only rows that use at most two distinct digits, the word 1010100 succeeds in seven steps. It fails on the full box. Thus even a test bank containing every possible two-letter seed alphabet is insufficient for proving a universal lower bound from two-letter witnesses. This restriction is separate from maximum rigidity for an individual cone.

## What the modular read cannot force

Write \(g_i=(p_{i+2}-p_{i+1})/2\), so the tail after the leading gap 1 in the usual prime difference triangle is twice the difference triangle of \(g\). Parity in this normalized tail is \((I+S)^t\) over \(\mathbf F_2\). A run of \(L\) even entries at height \(t\) therefore imposes \(L\) independent linear equations on its \(L+t\) parity inputs: the \(L\) rows of the rectangular difference matrix have distinct leftmost unit pivots. For the odd-prime residue bits \(r_i=(p_{i+1}-1)/2\bmod2\) this uses the same matrix with exponent \(t+1\), since \(g\bmod2=(I+S)r\).

No fixed modular probe can itself exclude arbitrarily wide modularly flat cones in the deterministic inverse criterion. Indeed, for any fixed modulus \(m\) and any desired width and depth, [Shiu's theorem on strings of congruent consecutive primes](https://doi.org/10.1112/S0024610799007863) gives a string of consecutive odd primes all equal modulo \(2m\), long enough to fill the cone. Every half-gap in that base, and therefore every absolute-difference value in the cone, is zero modulo \(m\). This is a statement about **divisibility**, not a claim that all those integer values are zero or belong to one two-valued integer set. It rules out a modular anti-flatness argument at fixed precision even for genuine consecutive primes.

There is also an exact extension test showing why a wheel alone cannot select the next gap. Given a finite genuine prime prefix \((2,3,\ldots,p_n)\), let \(c_0,\ldots,c_{n-1}\) be the rightmost entries of its rows, including \(c_0=p_n\), and \(C=\sum_j c_j\). When one appends \(z>p_n\), the new diagonal is the composition of folds \(x\mapsto |x-c_j|\) starting at \(z\). For \(z\ge C\), no fold turns and the new apex is exactly \(z-C\). Thus for any fixed modulus on which the next prime is a unit, there are arbitrarily large **prime** substitutes for that last entry with the very same fixed residue and a forbidden new apex (Dirichlet, taking the modulus even). The prefix is unchanged and every input still is prime, but the last prime is not required to be consecutive; this is precisely the information the example discards. The image of the original next prime may or may not be safe without a separate certificate.

The resulting target is not more parity digits in isolation. It is a prime-specific bound that excludes the *integer* zero or two-valued blocks in the relevant growing cones, or another uniform estimate controlling the higher states before binary contraction. Neither the width-11 controller nor the modular examples supply that bound.

## Integer replay

```js
for (let F=1;F<=11;F++) {
  const n=4**F, hi=4**(F-1), tr=[new Int32Array(n),new Int32Array(n)];
  const bad=new Uint8Array(n), start=[];
  for(let x=0;x<n;x++) {
    let y=x, j=1, prev=y&3, fails=prev>=2;
    for(let i=1;i<F;i++) {
      y>>=2; const next=y&3; fails ||= next>=2;
      tr[0][x]+=Math.abs(next-prev)*j; j*=4; prev=next;
    }
    tr[1][x]=tr[0][x]+Math.abs(prev-1)*hi;
    tr[0][x]+=prev*hi;
    if(fails){bad[x]=1;start.push(x);}
  }
  function bfs(initial) {
    const marker=new Int32Array(n), seen=new Set([initial.join(",")]);
    let queue=[[initial,""]], stamp=0;
    while(queue.length) {
      const next=[];
      for(const [v,w] of queue) for(let bit=0;bit<=1;bit++){
        const out=[]; stamp++;
        for(const x of v){const y=tr[bit][x];if(bad[y]&&marker[y]!==stamp){marker[y]=stamp;out.push(y);}}
        if(!out.length)return [w+bit,seen.size];
        out.sort((a,b)=>a-b);
        const key=out.join(",");
        if(!seen.has(key)){seen.add(key);next.push([out,w+bit]);}
      }
      queue=next;
    }
    throw Error("closure before success");
  }
  const [w,count]=bfs(start);
  if(w.length!==2*F)throw Error([F,w]);
  if(F===4){
    for(const x of start){
      let mask=0, y=x;
      for(let j=0;j<F;j++,y>>=2)mask|=1<<(y&3);
      let out=x;for(const b of "1010100")out=tr[+b][out];
      if(((mask.toString(2).match(/1/g)||[]).length<=2)&&bad[out])throw Error("restricted word");
    }
  }
  console.log({F,w,count});
}
```
