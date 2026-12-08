# The two Chan–Pak gaps as exact projective flag boards

This continues the [seven-term mirror construction](seven_word_curvature_fano_fourier_20261208.md), the [3/11 signed doubling chart](chanpak_signed_doubling_3_11_20261207/README.md), and the [two different omission mechanisms](chan_pak_gap_and_moore_balance_20261127/README.md). The result is an exact isomorphism for the finite core checks, not an equivalence of quadratic reciprocity with the unrestricted [bof–Royle conjecture as stated by Chan–Pak](https://arxiv.org/html/2308.10214#S6.SS5).

## 1. The exact reciprocity signs, and their limit

For odd prime p write m=2p+epsilon with epsilon=±1. Since gcd(p,m)=1, use the Jacobi symbol even when m is composite. The supplementary law and reciprocity give
    (m/p)=(epsilon/p),
    (p/m)=sgn(i↦−i on Z/m)·(epsilon/p)       for p≡3 mod4.
The sign is the parity of (m−1)/2 transpositions, not a claim that the nonzero residues of a composite form a field.

    p   eps   m   mirror sign   (m/p)   (p/m)
    3    +    7       −           +        −
    11   −   21       +           −        −

For **every** p≡3 mod4 the two signed children have these respective signatures. So signs alone cannot be the obstruction, even in the actual one-new-vertex move model. A concrete countertest uses outgoing masks (22,60,56,49,32,1) at height 19. Adding an apex of contact mask 49 gives **37=2·19−1**, and contact mask 56 on the **same parent** gives **39=2·19+1**. Both are permitted despite precisely reproducing the two gap sign triples. The mask uses bit i for an arc from the new vertex to i. This does not say that both children keep branching down the tree.

## 2. Exact isomorphism: the projective Singer mirror is edge reversal on a flag board

Let F=F_q, L=F_(q^3), and use L^×/F^× as the Singer labels of PG(2,q). Center at [1], and let the pencil lines through it be the q+1 vertices of a new board. To a noncentral projective point [u] assign the **ordered flag**
    (span_F(1,u), span_F(1,u^−1)).
The two lines are distinct; if equal, u would satisfy a quadratic over F, impossible for an element of degree three. This map is a bijection onto all ordered pairs of distinct pencil lines. For injectivity, if [u] and [v] give the same pair, write v=a+bu, v^−1=c+du^−1, with b,d nonzero. Multiplying gives
    bc u²+(ac+bd−1)u+ad=0.
Degree three forces c=a=0 and bd=1, so [v]=[u]. There are q(q+1) labels and the same number of ordered flags. Inversion is now exactly (i,j)↔(j,i), not pencil pairing (which stays in the fiber over i).

Thus the two projective clocks have the following precise gluing:
    q=2:   PG(2,2)=one marked center + both flags of each K3 edge,  1+2·3=7.
    q=4:   PG(2,4)=one marked center + both flags of each K5 edge,  1+2·10=21=2·11−1.
The “11” is ten mirror duads plus the common center: one can regard 21 as two eleven-slot readings sharing that center. In particular the signed multiplier calculation and the projective flag picture act on the **same looking reversal**, but only the flag picture remembers which pencil vertices are attached.

## 3. An exact identification of the finite omission checks

Choose one of each reciprocal pair of noncentral points. With the flag bijection this is exactly an orientation of every pencil-pair edge, i.e. a tournament on q+1 pencil lines. Use the marked projective point as one **extra tournament vertex** and independently choose its arc to each pencil line. This creates every labeled tournament on q+2 vertices with no restrictions. Thus the Fano and the 21-point boards encode the complete order-4 and order-6 charts, respectively. There are 2^(3+3)=64 and 2^(10+5)=32768 assignments.

[Busch's strong-component floor](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) and multiplicativity over the ordered strong components make these two finite charts exactly sufficient:
- If H=7, one component must have count 7, because 7 is prime. The bound H≥5^((s−1)/3) forces its order s≤4. Pad by singleton sources to order four if necessary. The full projective chart gives only 1,3,5.
- For H=21, after ruling out 7 the only possible nontrivial factorization through components is a single component of count 21 (the alternative 3·7 is unavailable). Its order is at most six, since at seven the floor is 25. Pad as above. The complete six-site flag chart misses 21; its strong sector meets both 19 and 23.

This gives a literal finite reduction of the two *exclusions*. It does not show why all remaining target counts occur. The Hamiltonian side still uses its strong-core floor and actual path enumeration. In particular, an exact attempt to treat each reciprocal duad as a separate directed triangle with support {i,j,private vertex} cannot forget disjointness. In the K5 case ten forced triangles would also force at least fifteen disjoint triangle pairs, so the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569) would give H≥1+2·10+4·15=81, not 21. This is a precise obstruction to a tempting stronger identification of the packets, not an obstruction to the flag encoding.

## 4. What the relative mirror stores and its sign forgets

When q is even, each pencil line away from the center is an affine F_q, so choose a nonzero translation as a within-line matching. For q=2 the matching is forced; for q=4 the three nonzero translations are exactly the three perfect matchings of its four points. Alternate this pencil matching with the inverse/reciprocal matching. Contracting the reciprocal steps to edges of K_(q+1) gives a circuit decomposition specified by pairing the incident edges at each vertex. The alternating cycles before contraction have twice the circuit lengths. Thus at 7 there is one alternating 6-cycle and the product of the two mirrors has two 3-cycles. At 21 all 3^5=243 transition systems have the following census:

    alternating lengths   number
    20                      132
    6 + 14                   60
    8 + 12                   30
    6 + 6 + 8                15
    10 + 10                   6

An alternating 20-cycle is therefore possible, not forbidden. The 6+14 sector does exhibit 3 and 7 simultaneously (the product permutes the two shores of each component in cycles of those lengths). Every choice has the *same sign* for each mirror, and their product is even. This gives a concrete test case for retaining the relative cycle types instead of reading quadratic signs as a Hamiltonian-path theorem.

## Exact replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
function mirror(d,poly,h){
  let M=(1<<d)-1,x=1,pow=[],log=[];
  for(let i=0;i<M;i++){pow.push(x);log[x]=i;x<<=1;if(x>>d)x^=poly;}
  check(new Set(pow).size===M);
  const n=M/h,Q=[0,...Array.from({length:h},(_,i)=>pow[i*n])], L=[], seen=new Set([0]);
  for(let i=1;i<n;i++)if(!seen.has(i)){
    let a=Q.map(b=>log[pow[i]^b]%n);a.forEach(j=>seen.add(j));L.push(a);
  }
  let f=Array(n);L.forEach((a,i)=>a.forEach(x=>f[x]=i));
  let flags=new Set();for(let i=1;i<n;i++){check(f[i]!==f[n-i]);flags.add([f[i],f[n-i]].join());}
  check(flags.size===n-1);
  const hist={};
  function rec(i,T){
    if(i<L.length){
      for(let a of Q.slice(1)){
        let v=L[i];Q.forEach((b,j)=>T[v[j]]=v[Q.indexOf(a^b)]);rec(i+1,T);
      }return;
    }
    let done=new Set([0]),lens=[];
    for(let j=1;j<n;j++)if(!done.has(j)){
      let stack=[j];done.add(j);for(let s of stack)for(let t of [T[s],n-s])
        if(!done.has(t)){done.add(t);stack.push(t);}
      lens.push(stack.length);
    }
    let s=lens.sort((a,b)=>a-b).join("+");hist[s]=(hist[s]??0)+1;
  }
  rec(0,[]);return hist;
}
check(mirror(3,11,1)["6"]===1);
let s=mirror(6,67,3);
check(["20","6+14","8+12","6+6+8","10+10"].map(x=>s[x]).join()==="132,60,30,15,6");
function H(R){
  const n=R.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
  for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;
  for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(D[s*n+i])
    for(let z=R[i]&~s;z;){let b=z&-z;z^=b;D[(s|b)*n+31-Math.clz32(b)]+=D[s*n+i];}
  return D.slice(F*n).reduce((a,b)=>a+b,0);
}
function chart(n){
  let vals=new Set();
  for(let mask=0;mask<2**(n*(n-1)/2);mask++){
    let R=Array(n).fill(0),k=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
      if(mask>>k++&1)R[j]|=1<<i;else R[i]|=1<<j;
    vals.add(H(R));
  }return [...vals].sort((a,b)=>a-b).join();
}
check(chart(4)==="1,3,5");
check(chart(6)==="1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45");
let T=[22,60,56,49,32,1];
const add=m=>T.map((row,i)=>row|((m>>i&1)?0:64)).concat([m]);
check(H(T)===19&&H(add(49))===37&&H(add(56))===39);
```
