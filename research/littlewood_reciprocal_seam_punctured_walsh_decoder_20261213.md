# Reciprocal seam lifts form a punctured Walsh code

The [reciprocal-address lift theorem](https://github.com/eliottcassidy2000/math/commit/4a5f1658a6c7b1116f6a6332232091818e94a5c1) describes $q^2/2$ legal height assignments over $K=\mathbb F_q$, $q=2^e$, $e\ge2$, in a fixed splitting. Write
\[
 h_i(x)=\operatorname{Tr}((d+b i)x),\qquad
 \operatorname{Tr}(bc)=1,\qquad i\in K,\ x\in K^\times,\ c\ne0.
\]
Each nonzero $x$ appears exactly once as an edge address at row $i$. This local family cannot complete the optimal mixed register; the decoder below does not remove that global obstruction. It recovers an actual lift in the fixed splitting from noisy row reads or separately observed oriented contact bits, not from the unordered comparison syndromes alone (all legal lifts have the same valid syndrome).

## Whole-row errors: punctured affine-line interpolation

A row is identified with the unique coefficient $d+bi\in K$ of its trace functional. For a nonzero difference of two lifts, if $\Delta b=0$ then all $q$ rows differ. If $\Delta b\ne0$, precisely one row agrees. Thus the exact minimum row distance is **$q-1$**. From any fixed legal lift the distance enumerator (including the word itself) is
\[
 1+q(q/2-1)z^{q-1}+(q-1)z^q.
\]
Indeed the nonzero slope differences run over the $q/2-1$ nonzero elements satisfying $\operatorname{Tr}(c\Delta b)=0$, and the intercept difference is arbitrary.

Any two intact rows interpolate the lift. More generally $u$ row substitutions and $v$ row erasures are guaranteed correctable precisely in the adversarial unique-decoding region $2u+v<q-1$. For sufficiency the distance gives uniqueness, or one can interpolate random pairs of remaining rows and accept only a legal affine word with at most $u$ disagreements. The promised regime guarantees a constant probability of choosing two intact rows, so the expected number of field operations is $O(q)$ with rows given as their coefficients. Necessity follows from taking two words at distance $q-1$, erasing some of the differing rows, and splitting the rest between the two candidates.

## Individual oriented contacts: Walsh transform after a shear

Fix one legal lift $h^0$ and remove it from every bit. The contact at $(i,x)$ then reads
\[
 \operatorname{Tr}(\Delta d\,x+\Delta b\,i x),
 \qquad \operatorname{Tr}(c\Delta b)=0.
\]
Change coordinates to $(x,y)=(x,ix)$. It is a bijection from the contact positions to $K^\times\times K$, because division by nonzero $x$ recovers $i$. Thus after the shear all the codewords are **ordinary additive characters on $K^2$, punctured at $x=0$**, whose second frequency lies in the trace hyperplane.

Each changed nonzero functional has weight $q/2$ on $K^\times$. In consequence the exact minimum distance on the $q(q-1)$ oriented contact bits is $q(q-1)/2$, and the same two-term row enumerator above applies after replacing every distance by $q/2$ times itself. The adversarial error/erasure bound is again $2u+v<q(q-1)/2$, with $u,v$ now counted in contacts.

An exact nearest-codeword algorithm takes signs of the noisy offset bits, assigns weight zero to erased observations and the punctured positions, and computes the Walsh transform on $K^2$. The coefficient at $(a,b)$ is the agreement score, twice the number of agreements minus the number of observed positions. Keep only frequencies with $\operatorname{Tr}(bc)=0$ and maximize the score, then restore the reference lift. This gives maximum-likelihood decoding for uniform substitution noise, or exact minimum Hamming distance on the observed positions, in $O(q^2\log q)$ arithmetic operations. It also makes clear why the contact metric and the row metric have different overhead: the same legal lift set becomes a two-symbol interpolation code by rows and a punctured Walsh code after unpacking the arcs.


## One read per edge, and arbitrary translated mixed lifts

The two oriented contacts on a tested edge have opposite **absolute** legal bits, so after subtracting a fixed legal reference they agree in every candidate difference. Thus one orientation per edge is enough. For the reciprocal chart the shear sends the two occurrences to $(x,y)$ and $(x,y+c)$. The frequency restriction $\operatorname{Tr}(bc)=0$ makes them the same character value. Decode on the smaller group $K\times(K/\mathbb F_2c)$, punctured at $x=0$: its minimum single-orientation contact distance is exactly $q(q-1)/4$, and the same Walsh method uses $q^2/2$ cells. If both orientations are read, sum the two signed observations in that cell to use both independently.

The same idea applies without a reciprocal address **within the translation orbit** of a legal lift of a full binary mixed cover, if one exists. In that setting the $q$ small projected rows form a doubly dual hyperoval, and each edge names the unique nonzero vector at the intersection of its two projected rows. Its coordinates are common to both contacts. As the edges range over all pairs, they enumerate the hole vectors $D$ once. Adding a global covector changes the single-orientation edge bits by the character of that hole vector. Hence the translated contact code is the ordinary Walsh code punctured to $D$. To perform exact nearest decoding, enter the oriented signed observations on $D$, zero elsewhere, and maximize its transform on the $q^2$-point quotient. This does not recover a different translation orbit.

The [translation row-distance law](https://github.com/eliottcassidy2000/math/commit/b656cd0552f4268e24408af9d341888b98f77061) allows $q-2$ or $q$ changed rows, each changing $q/2$ oriented contacts. Dividing by the exact contact duplication gives single-orientation distances **$q(q-2)/4$ and $q^2/4$**, respectively. The smaller occurs and is sharp for the translation orbit. The ability to decode such an orbit still does not produce the mixed cover or a first legal lift.
