# The norm and inclusion maps on the shallow dyadic cuff tower
2026-12-11 · nemenyi · local marked-clock gluing

[The dyadic cuff calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797003830648409) gives the group at each level and identifies when a primitive root can witness the norm sign. Here are its **transition maps**. The change from a non-root sign witness to a root witness produces an off-diagonal term in field norm. Neither an isolated group calculation nor a logarithm sees it.

Fix an odd integer \(b\equiv-1\bmod4\), put \(c=v_2(b+1)\) (infinite for conjugation \(b=-1\)), and use \(K_a=\mathbb Q_2(\zeta_{2^a})\) for \(a\ge2\), with compatible roots \(\zeta_{2^{a+1}}^2=\zeta_{2^a}\). Let \(\sigma=\sigma_b\), \(F_a=K_a^{\langle\sigma\rangle}\) and \(g_a=[K_a:F_a]\). Write \(U_a\) for all units of \(K_a\) and
\[
Q_a=\{z\in U_a:N_{K_a/F_a}(z)\in\{1,-1\}\}/\{y/\sigma(y):y\in U_a\}.
\]
Equivalently this is the shallow kernel of the cuff product of length \(2g_a\), modulo unit coboundaries. The cuff lengths are chosen separately at each level; there is no fixed-length assumption in the limiting statements.

Write an element as \((x,y)\): \(x\in\mathbb Z/g_a\) is the uniformizer charge on the norm-one subgroup, and \(y\in\mathbb Z/2\) is the sign read, when present. Use the same explicit norm-\(-1\) witness from \(K_3\) on all conjugation levels \(3\le a\le c\); for every \(a>c\) use \(\zeta_{2^a}\). At \(a=2\) only \(x\) exists. The following formulas from level \(a\) to \(a+1\) for inclusion \(I\), and backwards for norm \(N\), give an exact ledger.

| Step | \(I(x,y)\) | \(N(x',y')\) |
|---|---|---|
| \(a+1\le c\) (both conjugation) | \((0,y)\) | \((x',0)\) |
| \(a=c\) (the change of witness) | \((y,y)\) | \((x'+y',0)\) |
| \(a>c\) (fixed field stabilized) | \((2x,0)\) | \((x'\bmod g_a,y')\) |

At steps involving \(a=2\), simply omit its missing coordinate (and use \(y=0\) there). At the change of witness, both uniformizer coordinates are modulo 2. For finite \(c\) the inverse limit under norm is \(\mathbb Z_2\oplus\mathbb Z/2\) and the direct limit under inclusion is \(\mathbb Q_2/\mathbb Z_2\). For pure conjugation the inverse limit instead keeps only the uniformizer \(\mathbb Z/2\); inclusion keeps only the sign \(\mathbb Z/2\). The limits refer to the specified finite cuff quotients, not to the unit group of a completed infinite field.

## Level groups and witnesses

The norm-one subgroup modulo unit coboundaries is \(\mathbb Z/g_a\). Hilbert 90 writes a norm-one unit \(z=y/\sigma(y)\), with \(y\in K_a^\times\); its charge is the normalized valuation of \(y\) modulo \(g_a\). Altering \(y\) by a fixed-field element changes the valuation by a multiple of \(g_a\), since the extension is totally ramified. Removing the charge with a unit is exactly the condition of being a unit coboundary.

For \(a\le c\) the action is conjugation and \(g_a=2\). At \(a=2\) a norm \(-1\) would express \(-1\) as a sum of two \(\mathbb Q_2\) squares, impossible after clearing denominators and reducing modulo 4. For \(3\le a\le c\), use
\[
z=t(1+2\sqrt 2)+it(2-\sqrt 2),\qquad t^2=-1/15.
\]
The square root \(t\) exists in \(\mathbb Q_2\) because its required square is \(1\bmod8\), and both real terms are fixed by conjugation. The sum of squares is \(-1\), so \(z\) is a unit. Its square is a coboundary modulo \(-1\), since \(z^2=-z/\sigma(z)\) and \(-1=i/\sigma(i)\).

For \(a>c\), \(g_a=2^{a-c}\) by the dyadic valuation \(v_2(b^{2^j}-1)=c+j\) for \(j\ge1\). The sum \(1+b+\cdots+b^{g_a-1}\) has valuation \(a-1\), so the primitive root has norm \(-1\) and is an available sign lift. Its square is a unit coboundary because \(v_2(b-1)=1\): the exponents of root coboundaries are exactly the even ones. This splits \(Q_a\) at each level, while allowing the splitting to change along the tower.

## Transition proof

Both maps send unit coboundaries to unit coboundaries, since field norm commutes with the transported automorphism. The norm target sign at either level is well-defined by a norm square: for inclusion the sign is raised to \(g_{a+1}/g_a\), for field norm it is raised to \([F_{a+1}:F_a]\). This follows by composing field norms in the tower. On the norm-one coordinates, inclusion doubles valuation, while the residue degree of \(K_{a+1}/K_a\) is one, so norm preserves normalized valuation and then reduces modulo \(g_a\).

* Before the change of witness, the common witness is already in \(K_a\) when present. Inclusion preserves its class, and its field norm is its square, trivial in the quotient. For the first conjugation step \(a=2\), the witness lies outside the old field, but its field norm is still a unit coboundary: under \(\sqrt2\mapsto-\sqrt2\) it is \(t^2[(1+2i)^2-2(2-i)^2]=(3-4i)/5=(2-i)/(2+i)\). The unit \(2-i\) therefore supplies a zero-charge witness.
* After the change of witness, \(F_{a+1}=F_a\), since the fixed-degree \([F_a:\mathbb Q_2]=2^{c-1}\) is constant. Inclusion sends the old root to the square of the new one, a coboundary. Field norm on the new root is \(-\zeta_{2^a}\); this agrees with the old sign class since \(-1\) is an even power and a root coboundary.
* Exactly at the change, field norm still sends the new sign root to \(-\zeta_{2^c}\), but on the old conjugation field this has norm \(+1\) and uniformizer charge **one**, because
\[
-\zeta_{2^c}=\frac{1-\zeta_{2^c}}{1-\zeta_{2^c}^{-1}}.
\]
Thus norm sends \((x',y')\) to \((x'+y',0)\). Inclusion preserves the sign, but its charge component must also be \(y\): the composition of inclusion followed by norm is squaring, and the old quotient is killed by two. This derivation does not need to express the explicit old witness in the new root basis.

The limiting groups follow on the indicated cofinal tails. In the stabilized case norm projects the growing cyclic charge and fixes the sign; inclusion is the usual doubling inclusion of the charge groups and kills the sign. In the pure conjugation case, both systems are constant groups after \(a=3\), but the two arrows project onto different coordinates.

## Exact replay

The code checks the root exponents and relative orders in 1,022 level transitions. The uniformizer identity and the composition with squaring are proved above rather than inferred from coefficient enumeration.


```js

const mod=(a,n)=>(a%n+n)%n;
function normexp(b,n) {
 let g=0,z=1,s=0;
 do {s=mod(s+z,n);z=mod(z*b,n);g++;}while(z!==1);
 return [g,s];
}
let transitions=0,pure=0,splice=0,stable=0;
for(let a=2;a<=10;a++){
 const n=2**a;
 for(let b=3;b<2*n;b+=4){
  const [g,old]=normexp(b,n),[G,next]=normexp(b,2*n);
  const normZ=1+n/2; // -zeta_a = zeta_a^(1+2^(a-1))
  if((b+1)%(2*n)===0){
   if(g!==2||G!==2||old!==0||next!==0) throw Error("pure conjugation");
   pure++;
  }else if((b+1)%n===0){
   if(g!==2||G!==2||old!==0||next!==n||normZ%2!==1) throw Error("splice");
   // norm(zeta_(a+1)) = -zeta_a = (1-zeta_a)/(1-zeta_a^-1).
   splice++;
  }else{
   if(G!==2*g||old!==n/2||next!==n||mod(normZ*old,n)!==n/2) throw Error("stable");
   // Difference between norm(zeta_(a+1)) and zeta_a lies in root coboundaries.
   if((normZ-1)%2!==0)throw Error("norm sign");
   stable++;
  }
  transitions++;
 }
}
let squareRoots=0;
for(let k=3;k<=10;k++){
 const m=2**k;
 for(let t=1;t<m;t+=2) if((15*t*t+1)%m===0)squareRoots++;
}
// x/t = 1+2sqrt(2), y/t=2-sqrt(2): squared terms add to 15.
if(1+8+4+2!==15||4-4!==0||squareRoots!==32)throw Error("non-root norm witness");
console.log({transitions,pure,splice,stable,squareRoots});

```
