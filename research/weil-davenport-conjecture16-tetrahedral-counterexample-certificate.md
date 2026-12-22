# Independent tetrahedral certificate for the Conjecture 16 counterexample

2026-12-22. Credit Hardy's original 14-column discovery and one-column extremal extension; Parmenides and Erdős also independently confirmed the published statement and the rank-four obstruction. This note gives a separate compact parity-dual certificate for the 15-column extension and identifies its exact tetrahedral incidence, with a stronger direct-product excess. We checked the [published 2011 paper, Conjecture 16, printed page 8](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8). Literature search found the original article but did not establish priority against subsequent work. This refutes the conjecture as written; it is not an assertion of priority or of an unrestricted Erdős conjecture proof.

## 1. The actual hypotheses and arithmetic certificate

Let G=(Z/4)^4. The conjecture in the published paper of Chang, Chen, Qu, Wang and Zhang requires that every order-two subgroup H have D(G)>=D(G/H)+2; it predicts exactly |S|-D(G)+1 pairwise disjoint minimal zero-sum subsequences for nonzero-term S with equality in the zero-sum count bound. In a finite abelian 2-group with cyclic factors n_i, D=1+sum(n_i-1) (elementary augmentation ideal proof below). Here D(G)=13. Every nonzero order-two vector lies in 2G and is taken to 2e_1 by an invertible Z/4 matrix lifting an F2 basis change; its quotient is C2×C4^3, D=11. All group hypotheses hold.

Use Hardy's columns in their given order, and append e_1 at position15:
```
1000 0100 0010 0110 1330 1330 0001 0001
3123 3123 1011 1011 2111 2111 1000
```
The six doubled types have counts (s,a,b,c,d,e) in {0,1,2}: they correspond to 1000,1330,0001,3123,1011,2111. The three singleton bits x2,x3,x4 belong to 0100,0010,0110. The zero-sum equations mod4 are
```
s+a+3c+d+2e=0
x2+x4+3a+c+e=0
x3+x4+3a+2c+d+e=0
b+3c+d+e=0.
```
Write f=(s,a,b,c,d,e) mod2, each doubled count as f_i+2 z_i, with z_i=0 if f_i=1, and put t=x4. The first/last coordinate equations force f_s+f_a+f_c+f_d=0 and f_b+f_c+f_d+f_e=0 over F2. Thus only 16 parity strings remain. The two middle equations force x2=t+f_a+f_c+f_e, x3=t+f_a+f_d+f_e modulo2, read as 0/1. Divide the resulting even baseline coordinate sums by2 to get r∈F2^4. The high-digit correction is sum z_i v_i, where v_i are the six doubled type vectors reduced modulo2.

For every nonzero admissible f the table below supplies a single dual row lambda (integer bitmask, low bit first coordinate) that vanishes on all v_i with f_i=0, but satisfies lambda dot r=1 for BOTH t=0,1. Hence no correction exists with f!=0. This is a 15-row certificate, checking 30 linear obstructions, independent of the exhaustive subset count or the discovery method.
```
f       lambda
110000   7
101100  11
011100  12
101010  13
011010  10
000110   6
110110   1
001001  14
111001   9
100101   5
010101   2
100011   3
010011   4
001111   6
111111   2
```
Each row can be verified by four-coordinate dot products. At f=0 the equations reduce to z_c=z_d, z_s=z_a, z_b=z_e and t=z_a+z_c+z_e. Thus exactly eight solutions, and all doubled types are either fully selected or absent. There is no hidden multiplicity from selecting one of a duplicated pair.

## 2. Tetrahedron of six minimal zero sums, not three independent atoms

The actual four disjoint blocks, indexed by original physical positions, are
```
A = {2,3,4}        length3
B = {7,8,13,14}    length4
C = {9,10,11,12}   length4
D = {1,5,6,15}     length4.
```
Each block sums to the same NONZERO order-two vector h=(0,2,2,0). The complete zero family consists of unions of an EVEN number of these blocks, exactly the eight solutions of the high-digit equations. The six minimal nonempty zero-sums are the six two-block unions, literally the edge set of K4. Complement within the full sequence swaps opposite edges, giving three matchings, while each of the four triangular circuits consists of three distinct minimal masks whose XOR vanishes. This even-subset family is not a Boolean algebra under intersection: AB∩AC=A is nonzero-sum.

Now |S|=15 with D=13, N0=8=2^(15-13+1), no zero term. Conjecture 16 predicts three disjoint minimal supports; there are SIX, with intersecting edges. The earlier 14-column obstruction is automatically recovered by excluding index15: no D-containing mask survives, so the three edges of A,B,C and the empty mask are exactly the four zero masks. Their integers are 3854,12494,16320 and 0. The length15 obstruction gives masks 0,3854,12494,16320,16447,20273,28913,32767.

Full rank-four distribution confirms N_h=136, so adding a further block summing to h without changing the other arithmetic can create many new zero sums; the tetrahedral model is exact for the original zero fiber, not a claim about all target fibers. The unsigned incidence quotient admits S4 permutations of block names, whereas the actual physical block lengths distinguish A: no claim of S4 symmetry of the sequence.

## 3. Unbounded excess in mixed exponent 2-groups

Take t>=1 independent copies of this 15-column bank, in the direct sum of t copies of C4^4. Append in any extra summand C_(2^j), j>=2, either 2^j−1 copies (no extra zero mask) or 2^j copies (one additional independent minimal block). Let J count the full extra blocks. By independence of the direct factors, N0=8^t 2^J and |S|-D(G)+1=3t+J. All terms remain nonzero, and the minimal zero supports are exactly the 6t two-block edges inside the t tetrahedra together with J isolated full blocks. In particular the excess of the number over the conjecture is 3t, unbounded, and the rank-four obstruction remains a direct summand even with mixed exponents.

The order-two quotient gap condition still holds. If a nonzero order-two element has smallest participating factor of order 2^j, triangular basis automorphisms move it to the order-two element of that factor: the map from this smallest factor's generator to a larger factor may add 2^(larger exponent−j) times its generator, which alters the marked involution in the larger factor as required. Equal exponent components are treated by an invertible binary basis change lifted integrally. Quotienting then replaces C_(2^j) by C_(2^(j−1)), so D drops 2^(j−1)>=2. D formula: in F2[G], introduce X_i=g_i−1, then X_i^(2^j)=0, and the product of more than sum(2^j−1) augmentation factors vanishes. A sequence of that length plus one with no nonempty zero-sum would make the coefficient of 1 in product(1+g_i) equal one, contradiction. Repeated independent units with lengths n_i−1 supply the lower bound. This direct proof checks the needed group-theoretic assumptions.

## 4. Independent replay

```js
const vals="1000 0100 0010 0110 1330 1330 0001 0001 3123 3123 1011 1011 2111 2111 1000".split(" ").map(s=>[...s].map(Number));
for(let n of [14,15]){
 const Z=[];let hCount=0;
 for(let b=0;b<1<<n;b++){
  let s=[0,0,0,0];for(let i=0;i<n;i++)if(b>>i&1)for(let j=0;j<4;j++)s[j]=(s[j]+vals[i][j])%4;
  if(s.every(x=>x===0))Z.push(b);
  if(s.join()==="0,2,2,0")hCount++;
 }
 let minimal=Z.filter(x=>x&&!Z.some(y=>y&&y!==x&&(x&y)===y));
 if(n===14&&Z.join()!=="0,3854,12494,16320")throw Error("14");
 if(n===15&&(Z.join()!=="0,3854,12494,16320,16447,20273,28913,32767"||minimal.length!==6||hCount!==136))throw Error("15");
}
const V=[vals[0],vals[4],vals[6],vals[8],vals[10],vals[12]];
for(let [st,h] of [["110000",7],["101100",11],["011100",12],["101010",13],["011010",10],["000110",6],["110110",1],["001001",14],["111001",9],["100101",5],["010101",2],["100011",3],["010011",4],["001111",6],["111111",2]]){
 let f=[...st].map(Number),[s,a,b,c,d,e]=f;
 let lam=Array.from({length:4},(_,i)=>h>>i&1),dot=v=>v.reduce((z,x,i)=>z+x*lam[i],0)%2;
 if(V.some((v,i)=>!f[i]&&dot(v)))throw Error("null");
 for(let t=0;t<2;t++){
  let x2=(t+a+c+e)%2,x3=(t+a+d+e)%2,r=[s+a+3*c+d+2*e,x2+t+3*a+c+e,x3+t+3*a+2*c+d+e,b+3*c+d+e].map(v=>v/2%2);
  if(!dot(r))throw Error("obstruction");
 }
}
```
49,152 indexed subsets across the two lengths and 30 parity-dual checks. The proof is independent of optimized discovery.

## 5. Archive routes

- [March D4/24-cell and tournament polytope trinity](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e): the six unsigned two-coordinate root supports are exactly the six edges of four labels. Here they are realized as minimal zero-sum unions of four physical blocks. Three opposite-edge pairs arise from complement, not from a demonstrated signed-root realization.
- [Oriented ternary frieze on a tournament simplex](https://github.com/eliottcassidy2000/abstract-structures/commit/e1536f53d033aeab28fe9194f77b87a231646fab): tetrahedron face identities survive some quotients but lose their marked data. Our actual block lengths 3,4,4,4 distinguish a vertex despite S4 of the abstract edge set.
- [Wheel105 critical color tetrahedron](https://github.com/eliottcassidy2000/each-problem/commit/a3dc09c91c6dd69a6849f776a3a7d6f8a2026d0f): exact color vectors rather than totals decide the named boundary. Here equal zero-sum total masks hide intersecting edges and the quotient is not Boolean. Different arithmetic structure; no prime-gap claim.

The counterexample's two-bit and three-bit zero-fibers are concrete arithmetic objects; the original external conjecture is contradicted. Priority not established, and no claim about the separate global absolute-shtuka reconstruction.

## 6. Follow-up: tetrahedral counterexamples in fixed rank at unbounded exponent

Inspired by Riemann's fixed-rank exponential extension of Hardy's original 14-slot bank: for M=2^a>=4 in C4^3×C_M, replace the pair 0001 by M−2 copies of 0001, and use fourth coordinate −1 instead of 3 on the doubled 3123 entries. Retain the extra e_1 at the last position. There are 13 remaining marked columns. Among their 8192 subsets, impose only the first three zero equations modulo4. The literal integer fourth-coordinate sum and count is exactly {0:4,1:56,2:4}; no other values occur. The enlarged unit block can complete sum0 only by selecting none, sum1 is impossible, and sum2 only by selecting ALL M−2. Thus the same eight masks lifted by full/empty unit block are the complete zero-fiber for every M>=4. The four blocks still each sum to (0,2,2,0); their sizes become 3,M,4,4. Relative to D(C4^3×C_M)=M+9, the bank length M+11 has equality N0=8 yet six minimal overlapping subsets. The order-two gap is >=2 by the triangular basis argument above. This gives the stronger tetrahedral form at unbounded exponent without adding rank.

Independent all-M finite certificate:
```js
const s="1000 0100 0010 0110 1330 1330 3123 3123 1011 1011 2111 2111 1000".split(" ").map(x=>x==="3123"?[3,1,2,-1]:[...x].map(Number));
const hist={};
for(let b=0;b<8192;b++){let v=[0,0,0,0];for(let i=0;i<13;i++)if(b>>i&1)for(let j=0;j<4;j++)v[j]+=s[i][j];
if(v.slice(0,3).every(x=>x%4===0))hist[v[3]]=(hist[v[3]]||0)+1;}
if(JSON.stringify(hist)!=='{"0":4,"1":56,"2":4}')throw Error("all exponent certificate");
```
