# Four odd-clock triangle returns separate a fifth-root mode from a binary shear

Starting from [Nemenyi's three-triangle affine subgroup](https://github.com/eliottcassidy2000/math/blob/37571da640234afd7f4650acf7787a4e4e8f17c0/05-knowledge/results/odd_clock_three_triangle_affine_holonomy_order_96_20261211.md), take the product \(P=T_1T_2T_3T_4\) of any four distinct third slots around the same directed edge. It has order **5 at width 7, and 10 at every odd width at least 9**. More precisely, on the binary losing-direction space it has only the following indecomposable summands:
\[
 [1],\quad J_2(1),\quad \text{the companion of }x^4+x^3+x^2+x+1 .
\]
In particular the new factor two never thickens a fifth root; it is a separate shear based at eigenvalue one. There is no width-five four-generator case.

## All fixed words reduce to a bounded active core

For \(t\) marked generators, freeze every matching pair touching none of the \(t\) marked residual labels. Every \(T_k\) with a marked \(k\) preserves those outside pairs: its four-way local switch touches just the pair incident to \(k\) and the exposed triple. If \(r\) pairs remain, they each contain a mark, so \(r\le t\) and the core has \(3+2r\le2t+3\) labels. Thus *every* word in \(t\) named triangle operators has the same relations at all odd widths \(m\ge2t+5\): there every possible core has appeared, and further width only repeats the same blocks. More generally the number of copies of core \(r\) at width \(m\) is
\[
 \binom{m-2-t}{\,3+2r-t\,}(m-6-2r)!!,
\]
when feasible, with \((-1)!!=1\). Choose its unmarked core labels and match the frozen outside ones. This supplies an explicit finite all-width decision rule for any proposed relation in a fixed number of marked loops. It is not a determination of the full group whose number of generators grows with \(m\).

For \(t=4\) the possible cores \(r=1,2,3,4\) have sizes \(10,75,360,840\). The exact basis computation below gives
\[
\begin{array}{c|rrrr}
r & 1&2&3&4\\
\operatorname{rank}(P-I)&4&38&210&528\\
\operatorname{rank}(P-I)^2&4&28&160&416\\
\operatorname{rank}(P^5-I)&0&10&50&112\\
\operatorname{ord}(P)&5&10&10&10 .
\end{array}
\]
Since \(P^{10}=I\), its binary minimal polynomial divides \((x-1)^2\Phi_5(x)^2\). The \(\Phi_5\) summand has dimension \(\operatorname{rank}(P-I)^2\). The difference of the first two rows counts the size-two blocks at one. It already exhausts the rank of \(P^5-I\), so no \(\Phi_5^2\) block occurs. In the four respective cores the numbers of \([1]\), \(J_2(1)\), and \(\Phi_5\)-companion blocks are
\[
 (6,0,1),\quad (27,10,7),\quad (100,50,40),\quad (200,112,104).
\]
Width seven contains only core 1; every width at least nine has core 2. This proves both the order and the spectrum claims.

## Complete exact core replay

~~~js
function sub(A,k){if(!k)return [[]];return A.flatMap((a,i)=>sub(A.slice(i+1),k-1).map(s=>[a,...s]))}
function mat(A){if(!A.length)return [[]];return A.slice(1).flatMap((b,i)=>mat(A.slice(1).filter((_,j)=>i!==j)).map(r=>[[A[0],b],...r]));}
function core(t,r){let F=Array.from({length:3+2*r},(_,i)=>i),X=sub(F,3).flatMap(S=>mat(F.filter(i=>!S.includes(i))).filter(R=>R.every(P=>P.some(i=>i<t))).map(R=>({S,R})));
return F.slice(0,t).map(k=>{let B=new Map(),C=[];X.forEach(({S,R},j)=>{let P=R.find(x=>x.includes(k));if(!P){C[j]=[j];return}let h=S.concat(P.find(x=>x!==k)).sort((a,b)=>a-b).join()+"/"+JSON.stringify(R.filter(x=>x!==P));if(!B.has(h))B.set(h,[]);B.get(h).push(j)});for(let b of B.values()){if(b.length!==4)throw Error("block");for(let j of b)C[j]=b.filter(x=>x!==j)}return C;});}
function act(G,v){for(let C of G){let w=new Set;for(let i of v)for(let j of C[i])w.has(j)?w.delete(j):w.add(j);v=w;}return v}
function rank(V){let B=new Map;for(let a of V){let x=0n;for(let z of a)x^=1n<<BigInt(z);while(x){let b=x&-x;if(!B.has(b)){B.set(b,x);break}x^=B.get(b)}}return B.size}
for(let r=1;r<=4;r++){let G=core(4,r),n=G[0].length,V=Array.from({length:n},(_,i)=>new Set([i]));
let diff=(v,d)=>{let u=v;for(let t=0;t<d;t++)u=act(G,u);let x=new Set(v);for(let j of u)x.has(j)?x.delete(j):x.add(j);return x};
let U=V.map(v=>diff(v,1)),out={r,n,r1:rank(U),r2:rank(U.map(v=>diff(v,1))),r5:rank(V.map(v=>diff(v,5))),order:[1,2,5,10].find(d=>V.every(v=>!diff(v,d).size))};console.log(out);}
~~~
