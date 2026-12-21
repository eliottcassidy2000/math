# The exact two-gap wheel for every Gilbreath cap

[The prior two free cap drops](https://github.com/eliottcassidy2000/abstract-structures/blob/53d50e8b777d4f7908ba6ca6be267370d0ca2750/abstract-concepts/gilbreath-two-free-wheel-cap-drops-and-laminar-fault-repair.md) used a small wheel on six caps. The wheel has a uniform exact form: there is always a modulus 3 or 3q, and both the first useful extra prime q and the maximum walk length in that wheel can be read from the cap B. The result is local to a genuine capped prime cone; it does not find a cap or imply general cooling to 1.

## The residue graph

Take B>=3. The vertices are units modulo the stated modulus; the two allowed increments are 2 and 2B (raw half-gaps 1 and B). Put h(q)=pi(q)-1, the number of odd primes at most q.

* If B is 1 mod 3, take q=3 and modulus 3. The two moves are the same and the maximal walk length is L=1.
* If B is 0 mod 3, take q>=5 the smallest prime not dividing B, and let a be the least positive inverse of B mod q. Modulo 3 the B move fixes the unit residue, while the short move can occur at most once. Modulo q divide coordinates by 2B, so a B move is +1 and a short move is +a. With no short move the length is at most q-2. With a short move from unit x to unit y, the longest first and last +1 stretches run from 1 to x and from y to q-1, respectively. The total is q-1+x-y. If a=1 there is no admissible wrapped jump and L=q-2. If a>=2 the wrapped move from q-1 to a-1 is legal and gives the exact maximum L=2q-1-a. The required starting residue modulo 3 and the starting residue modulo q combine by CRT.
* If B is 2 mod 3, take q>=5 the smallest prime not dividing B+1, and let a be the least positive inverse of B+1 mod q. Modulo 3 the two moves must alternate. Modulo q divide by 2(B+1). Read the alternating phase starting with the short move. In a period of 2q vertices beginning at paired coordinate zero, a bad even vertex is at position 0 and the bad odd vertex is at position d=2(q-a)+1: paired coordinates advance +1 and the intermediate coordinate adds a. Between successive bad vertices a cyclic spacing D gives D-1 good vertices, or D-2 legal steps. Thus L=max(d,2q-d)-2, exactly. An arbitrary phase is a cyclic translate and modulo 3 selects the matching two-state walk.

The extra prime threshold is necessary for these primorial wheels: in the B=0 class, if all included primes above 3 divide B, the B move fixes every residue. In the B=2 class, if they all divide B+1, the alternating walk closes after two moves; at each included prime choose a short move whose two endpoints are units and glue the choices by CRT. These are formal unit walks, not claimed prime realizations. The formula independently reproduces the six earlier exact lengths: B=(77,74,66,57,43,36) gives L=(5,7,3,6,1,3).

## Two unconditional levels of improvement, conditional on the local cap

In a genuine prime cone of half-gaps in [1,B], the first absolute-difference row is capped by B-1. To attain B-1 at depth t>=2, every row-one leaf must be 0 or B-1, by the extreme-shelter implication, and at least one is B-1. It comes from the adjacent raw pair {1,B}; propagating through every other zero or maximal difference forces the whole raw cone word to use only {1,B}. Thus at depth
```
R = max(2,L+h(q)),
```
the normalized apex is at most B-2: its R+1 raw gaps cannot all have these two sizes. At most h(q) initial gaps start at a prime <=q. After those, only mod-3q units remain (or mod-3 units when q=3), so at most L gaps remain. If the cone starts beyond q, use max(2,L) instead. Larger depths also work by the same argument. No fixed first row or sparse integer observation is assumed beyond the true local cap and prime adjacency.

In both nontrivial cases L<=2q-3, and the least excluded prime is O(log B) by the Chebyshev bound: the product of odd primes below q divides B or B+1. See [Rosser–Schoenfeld](https://doi.org/10.1215/ijm/1255631807) for classical bounds of this kind. With B the product of the odd primes up to z, a wheel using only those primes still admits the constant B-step loop, so logarithmic scale for the largest required prime is inherent to a uniform primorial-wheel argument. This is not a lower bound for the actual primes.

For B=2^k+1 with k>=1, modulo 3 puts B into the 0 or 2 class. The relevant B or B+1 is never divisible by 5, as is checked from the four powers of 2 mod 5. Hence q=5 and R<=9 for the entire family. For Fermat rungs 3 and 5 the exact R here is 9, and for every later Fermat number R=7, independently of whether the Fermat number is prime. It is a statement about the cap role, not a Fermat-primality test.

## Exact cross-check

For each B=3,...,10000, construct the stated residue graph, including parallel labeled edges, topologically sort it and count longest edge paths. All 9,998 values match above.

```js
const prime=q=>{for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>=2;};
const gcd=(x,y)=>y?gcd(y,x%y):x;
function exact(B){
 if(B%3===1)return [3,1];
 const M=B+(B%3===2);
 let q=5;while(!prime(q)||M%q===0)q+=2;
 let a=1;while(a*M%q!==1)a++;
 const d=2*(q-a)+1;
 const L=B%3===0?(a===1?q-2:2*q-1-a):Math.max(d,2*q-d)-2;
 return [3*q,L];
}
for(let B=3;B<=10000;B++){
 const [W,L]=exact(B),ok=Uint8Array.from({length:W},(_,i)=>gcd(i,W)===1);
 const deg=new Uint16Array(W),long=new Uint16Array(W),todo=[];
 for(let i=0;i<W;i++)if(ok[i])for(const s of [2,2*B])if(ok[(i+s)%W])deg[(i+s)%W]++;
 for(let i=0;i<W;i++)if(ok[i]&&!deg[i])todo.push(i);
 let mx=0;
 for(let j=0;j<todo.length;j++){
  const i=todo[j];mx=Math.max(mx,long[i]);
  for(const s of [2,2*B]){const v=(i+s)%W;if(ok[v]){long[v]=Math.max(long[v],long[i]+1);if(--deg[v]===0)todo.push(v);}}
 }
 if(todo.length!==ok.reduce((x,y)=>x+y,0)||mx!==L)throw Error(B);
}
```
