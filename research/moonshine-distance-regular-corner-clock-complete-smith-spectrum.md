# All Smith factors of a distance-regular corner clock

This gives a closed integral spectrum for the distance-regular
part of the [merged-clock program](https://github.com/eliottcassidy2000/abstract-structures/blob/14bf998a9802eaf27f85b115f26e5b17802ae2cd/abstract-concepts/moonshine-merged-grid-first-surviving-smith-layer.md).
The ordinary path of length greater than one edge is not generally
distance-regular. Here the Cartesian powers of a two-site path
are hypercubes, and complete-graph axes give Hamming graphs.
The sphere relations are the classical association-scheme setup
(see [Delsarte's treatment](https://gilkalai.wordpress.com/wp-content/uploads/2024/01/dels_lin1.pdf)).

Let A be the adjacency matrix of an undirected distance-regular
graph of diameter D. Let b_i and c_i be the outward and inward
neighbor counts at distance i from a named vertex o, and let a_i
be the number remaining at that distance. The N×N corner Hankel
matrix is H_(ij)=(A^(i+j))_(oo), 0≤i,j<N.

**The Smith factors** are the first min(N,D+1) members of

```
s_0=1,     s_k = product_(j=1)^k b_(j−1)c_j.
```

Any remaining factors are zero. This statement is over the integers,
and gives every prime-power layer and every leading truncation,
not just the dimension over Q or the first digit.

## Integral distance-sphere diagonalization

Write u_i for the indicator vector of the i-th distance sphere.
Since A u_i=b_(i−1)u_(i−1)+a_i u_i+c_(i+1)u_(i+1), choose
monic polynomials Q_0=1, Q_1=x−a_0 and

```
Q_(i+1)=(x−a_i)Q_i−b_(i−1)c_i Q_(i−1).
```

Induction gives Q_i(A)u_0=(c_1⋯c_i)u_i for i≤D, and the
next polynomial kills u_0 because there is no next sphere.
For i>D continue with monic multiples x^(i−D−1) Q_(D+1).
The change from monomials is unit triangular over Z, hence
unimodular. The Hankel matrix is the Gram matrix of A^i u_0,
so this change on both sides diagonalizes it. Spheres have
disjoint supports and sphere i has size ∏_{j≤i} b_(j−1)/c_j
by counting the edges between consecutive spheres. Its squared
scaled norm is exactly s_i. Consecutive entries divide each
other. This proves Smith form without an eigenvalue calculation.

## The complete-grid, Johnson, and Petersen cases

For Hamming graph H(q,r), a product of q copies of K_r, an
outward step changes one of the q−i coordinates agreeing with o,
to any of r−1 values; an inward step resets one of the i
disagreeing coordinates. Thus b_i=(q−i)(r−1), c_i=i, and

```
s_k = (k!)^2 binom(q,k) (r−1)^k,   0≤k≤q.
```

For a prime p dividing q, write t=v_p(q), v=v_p(r−1).
If v=0 the first nonunit layer is t and occurs exactly p−1
times in the full block: up to k=p−1 neither k! nor any
factor q−i with 0<i<k contributes a p, while the factor k=p
adds at least one. If v>0 the first nonunit layer is t+v and
occurs exactly once, since each step adds at least v.

For Johnson graph J(n,k), with k≤n/2, b_i=(k−i)(n−k−i)
and c_i=i² by independent choices of the element removed
and added. Hence s_i=(i!)²(k)_i(n−k)_i with falling factorials.

Petersen and K_(3,3) are both cubic and have diameter two.
They have sphere intersection data (b_0,b_1;c_1,c_2) equal
to (3,2;1,1) and (3,2;1,3) respectively. Their Smith lists
are (1,3,6) and (1,3,18). The rank mod 3 agrees, but the
last factor has one ternary digit in Petersen and two in
K_(3,3). A shared degree and a shared first-prime rank do
not determine the next precision. This is an undirected
corner-walk calculation, not a directed tournament equivalence.

## Replay

Literal adjacency walks and exact triangular elimination check
34 graphs in the Hamming, Johnson, Petersen, and K_(3,3)
families. The test includes two extra indices beyond the rank.

```js
function check(nodes,adj,D){
 const k=D.length+2, M=[], z=nodes.map((_,i)=>i===0?1n:0n);
 let v=z;
 for(let j=0;j<2*k-1;j++){
  M.push(v[0]);v=adj.map(js=>js.reduce((a,b)=>a+v[b],0n));
 }
 const H=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>M[i+j]));
 for(let i=0;i<D.length;i++){
  if(H[i][i]!==D[i])throw Error("pivot");
  for(let a=i+1;a<k;a++)for(let b=i+1;b<k;b++){
   const z=H[a][i]*H[i][b];if(z%D[i])throw Error("division");H[a][b]-=z/D[i];
  }
 }
 for(let i=D.length;i<k;i++)for(let j=D.length;j<k;j++)if(H[i][j])throw Error("rank");
}
const diag=(q,F)=>{const a=[1n];for(let i=1;i<=q;i++)a.push(a.at(-1)*BigInt(F(i)));return a;};
let n=0;
for(let r=2;r<=5;r++)for(let q=1;q<=5;q++){
 const nodes=Array.from({length:r**q},(_,i)=>i),adj=nodes.map(x=>{
  const L=[];let f=1;
  for(let i=0;i<q;i++,f*=r){const z=Math.floor(x/f)%r;for(let d=0;d<r;d++)if(d!==z)L.push(x+(d-z)*f);}
  return L;
 });
 check(nodes,adj,diag(q,i=>i*(r-1)*(q-i+1)));n++;
}
const pc=x=>x.toString(2).replaceAll("0","").length;
for(let v=4;v<=9;v++)for(let k=2;k<=v/2;k++){
 const nodes=Array.from({length:2**v},(_,i)=>i).filter(i=>pc(i)===k);
 check(nodes,nodes.map(x=>nodes.flatMap((y,j)=>pc(x^y)===2?[j]:[])),diag(k,i=>i*i*(k-i+1)*(v-k-i+1)));n++;
}
const P=Array.from({length:10},(_,i)=>i);
check(P,P.map(i=>P.filter(j=>i<5? j===(i+1)%5||j===(i+4)%5||j===i+5 : j===5+(i-5+2)%5||j===5+(i-5+3)%5||j===i-5)),[1n,3n,6n]);
const K=[0,1,2,3,4,5];
check(K,K.map(i=>K.filter(j=>(i<3)!==(j<3))),[1n,3n,18n]);
console.log(n+2);
```
