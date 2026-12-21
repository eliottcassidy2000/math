# A repeatable determinant-two seam and its integral tensor powers

Start with the [cap-six fixed-span crown](https://github.com/eliottcassidy2000/math/blob/3bc3f96c0614160dbb7e9d573a030d9753653982/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md), at residue 271 modulo 1155. Its three prefixes are 3263, 3245, 3623; its suffixes are 453436, 615436, 633436. The first four symbols of its fourth-row output were unreported in the original local model. To embed it in an ongoing common observation, use the four-gap history **1357**. It gives state (7,2,0,0), and every prefix now emits **2112**. Every accepted suffix emits **111111** and every one of the nine combinations ends in the same state (6,3,2,2). The rejected corners differ in the fourth row but not the terminal state. A literal census of the four-gap histories at 271 shows that no history capped at six makes all three prefix observations equal; seven is sharp for this crown and this residue, not for all possible crowns.

The union of the nine paths and the history has 18 sites. Its class counts mod 13,17,19,23 are respectively 11,13,12,13; it is wheel-legal at the original phase, and primes above 18 cannot cause a cover. Thus on any finite odd wheel W divisible by 1155, there are exactly K=product(p−nu_p) over the added primes suitable start sites per period. All are a multiple of 1155 half-span apart. At each site the fixed history resets the four drivers, and the nine corners share a terminal state, so deterministic connectors glue all the sites at the carrier-sharp cap J(W), the largest reduced-residue gap. This is the same sharp-cap gluing as for the [five-way tile](https://github.com/eliottcassidy2000/math/blob/05ca401fd27120ab1e950d7941a70bcd8b0c928f/research/hadamard-gilbreath-five-way-repeatable-any-finite-wheel.md). Both families coexist: their base phases 271 and 1066 are separated by 180 and 975 half-span steps around the wheel, much more than the trimmed tile widths.

## A single multi-cut flattening with deep integral defects

Report the common accepted fourth-row word for all selected crowns. Make rows the tuple of the K prefix choices, columns the tuple of the K suffix choices. This is a multi-cut flattening, not a single physical prefix–suffix cut. Up to column permutation the acceptance matrix is (J_3−I_3) tensor-powered K times. Since the local Smith diagonal is (1,1,2), its integral tensor has Smith factor 2^j with multiplicity binom(K,j)*2^(K−j) for j=0,...,K. In particular there is a cyclic cokernel component of order 2^K, while its rank drops from 3^K over Q to 2^K over F2. These are Smith factors of the exact marked flattening, not a claim about the Smith factors of a larger unmarked incidence matrix.

For example the wheel through 17 has eight crown sites and one five-way site. Holding the latter's option fixed, the exhibited matrix has rational rank 6,561, mod-2 rank 256, and a Smith factor 256. Allowing the five-way switch multiplies the number of tapes by five at unchanged output. This is finite-wheel geometry, not a prime realizability claim.

```js
const P=["3263","3245","3623"],S=["453436","615436","633436"],W=[3,5,7,11];
function fold(E,g){let a=[g],x=g;for(const y of E)a.push(x=Math.abs(x-y));return [a.slice(0,4),a[4]];}
function read(E,w){let s="",b;for(const g of w){[E,b]=fold(E,+g);s+=b;}return [E,s];}
function legal(h){let q=271-2*[...h].reduce((a,b)=>a+Number(b),0);if(!W.every(p=>q%p))return false;for(const g of h){q+=2*Number(g);if(!W.every(p=>q%p))return false;}return true;}
for(let a=1;a<=6;a++)for(let b=1;b<=6;b++)for(let c=1;c<=6;c++)for(let d=1;d<=6;d++){
 const h=""+a+b+c+d;if(legal(h)&&new Set(P.map(w=>read(read([],h)[0],w)[1])).size===1)throw Error("cap six");
}
const h="1357",want=[["111111","111111","113111"],["111111","131111","111111"],["131111","111111","111111"]];
let U=new Set([-32,-30,-24,-14,0]);if(!legal(h))throw Error("history");
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let [E,prefix]=read(read([],h)[0],P[i]),[F,suffix]=read(E,S[j]);let x=0;
 for(const g of P[i]+S[j]){U.add(x+=2*Number(g));if(!W.every(p=>(271+x)%p))throw Error("wheel");}
 if(prefix!=="2112"||suffix!==want[i][j]||F.join()!=="6,3,2,2"||x!==78)throw Error("mark");
}
if([13,17,19,23].map(q=>new Set([...U].map(x=>(x%q+q)%q)).size).join()!=="11,13,12,13")throw Error("phase");
```
