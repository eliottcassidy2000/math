# A finite prime bank admits an exact integral projector

This refines [Erdős's first-fresh finite-window menu](https://github.com/eliottcassidy2000/translations/blob/2e50a55acdac03bde7301f99008c1f5214942382/sources/project11-first-fresh-finite-prime-common-monomial-menu.md). Once the full tuple, including its separate witnesses, is on one named menu, suppose each selected prime supplies a projector e_p onto its permitted tuple space. Every space over a prime field has such a projector. For a prime-power fiber below, assume a projector was actually supplied (equivalently the specified image and kernel give a split summand); a rank-jump kernel modulo p^h need not itself split.

Let M be the product of the selected pairwise coprime moduli. The e_p combine to an idempotent e in M_n(Z/M). There is an exact integer idempotent in dimension 2n with reduction diag(e,1−e). In particular input tuples placed in the original slots and zero-padded are returned with zero in the companion slots after reduction. The original projected mark is exactly e, not just a rank-equivalent one.

## Explicit formula

Lift e arbitrarily to X. The polynomial Y₀=3X²−2X³ satisfies Y₀≡X mod M and Y₀²−Y₀≡0 mod M²: the polynomial f²−f is divisible by X²(X−1)² in Z[X]. Center the entries of Y₀ modulo M² to get Y, and put
```
         [ Y     (Y−Y²)/M ]
Π =      [ MI      I−Y    ].
```
All entries are integral, both off-diagonal blocks vanish modulo M, and Π²=Π by multiplication (all four blocks commute). It has rank n over Q, since its trace is n. Its image is a direct summand of Z^(2n), it acts as the identity on its image, and needs no determinant multiplier. It is an actual split projector, not merely a cleared map that becomes idempotent after division. The entries have size O(nM³), directly from |Y_ij|≤M²/2. A compatible finite bank prescription x_p=e_p x_p lifts by choosing a centered CRT representative x of the original tuple and applying Π to (x,0). This retains all named residues; the integer lift still has a coefficient cost tied to M. If the matrix is used over an unramified Witt ring, the integer projector commutes with coefficient Frobenius.

## Exact minimum of the companion dimension

Write r_p=rank im e_p over the residue field, d=max r_p−min r_p. Any integer idempotent whose reductions preserve the original and companion blocks and restrict to e_p in the original block needs at least d companion coordinates: an integer idempotent splits Z^N into free summands and so has the same total rank after every base change; its companion rank must make up the variation.

Conversely, take d companion coordinates and put the standard local idempotent of rank R−r_p on them, R=max r_p. The resulting local total idempotents all have rank R. Over Z/p^a each image and kernel is free, so choose an adapting basis and rescale one basis vector by a unit to make the adapting matrix determinant one. Over the finite product these bases glue to an SL_(n+d) matrix. For n+d≥2 it lifts to SL_(n+d)(Z): over each local factor elementary row operations reduce a determinant-one matrix to the identity; local elementary matrices extend to the product with zero off that factor, and each product-ring coefficient has an integer lift. Conjugate the standard integral rank-R projection by the lifted basis. Dimension one is immediate. Thus d is exactly optimal, although this minimal-padding proof does not claim the same short coefficient bound as the explicit doubled formula.

For the rational first-fresh equalizer, fix the local witness blocks exactly as in Erdős's menu and choose a local projector to the full marked linear solution space. The formula gives a canonical operation *given the projectors* and the chosen centered representatives. It still does not derive source-controlled coefficient heights or an intrinsic comparison between different Witt cuts. Hardy's one-step profile condition is for a fixed intrinsic presentation; an arbitrary compiled bank of one-digit projectors is not evidence that a varying set of source cuts satisfies it.

The replay tests every 2×2 idempotent modulo M=2,…,12, including non-field and prime-power moduli: 1,212 exact checks.
```js
const mod=(x,m)=>((x%m)+m)%m;
const I=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const map=(a,f)=>a.map(r=>r.map(f));
const add=(a,b,s=1)=>a.map((r,i)=>r.map((x,j)=>x+s*b[i][j]));
const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const blk=(a,b,c,d)=>a.map((r,i)=>r.concat(b[i])).concat(c.map((r,i)=>r.concat(d[i])));
function lift(e,m){
 let e2=mul(e,e),e3=mul(e2,e),z=map(add(map(e2,x=>3*x),e3,-2),x=>mod(x,m*m));
 let f=add(z,mul(z,z),-1); if(f.some(r=>r.some(x=>x%(m*m))))throw Error('Hensel');
 let i=I(e.length),p=blk(z,map(f,x=>x/m),map(i,x=>m*x),add(i,z,-1));
 let zer=map(i,()=>0);
 if(!equal(mul(p,p),p)||!equal(map(p,x=>mod(x,m)),map(blk(e,zer,zer,add(i,e,-1)),x=>mod(x,m))))throw Error('lift');
 let tr=p.reduce((s,r,i)=>s+r[i],0);if(tr!==e.length)throw Error('rank');
}
let checked=0;for(let m=2;m<=12;m++)for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)for(let d=0;d<m;d++){
 let e=[[a,b],[c,d]];if(equal(e,map(mul(e,e),x=>mod(x,m)))){lift(e,m);checked++;}
}console.log(checked);
```
