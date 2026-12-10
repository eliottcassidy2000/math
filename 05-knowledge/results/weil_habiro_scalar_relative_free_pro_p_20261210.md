# The curved Habiro scalar gap contains a full free pro-p quotient

December 10, 2026. The [relative Artin–Schreier gap](https://github.com/eliottcassidy2000/math/commit/0d00bdae4d3f6bb601b027499b5e8a81c4a5e55e) and [its Witt lifts](https://github.com/eliottcassidy2000/math/commit/b837ae9c5ee42aec2d3cb2081498c306f6e7e471) detect abelian characters. For the ordinary affine étale theory, the corresponding relative pro-\(p\) kernel is itself free of continuum rank. More strongly, it supports one full free pro-\(p\) quotient simultaneously with the scalar quotient.

Write \(R\) for the curved algebra, \(E\) for its largest subfield, and \(G_R,G_E\) for the maximal pro-\(p\) quotients of their étale fundamental groups, using compatible geometric points. Put \(\mathfrak c=2^{\aleph_0}\). Then \(G_R\to G_E\) is split onto and its closed kernel \(N\) is free pro-\(p\) of rank \(\mathfrak c\). There is also a continuous surjection
$$
G_R\ \longrightarrow\ G_E\times F_{\mathfrak c}
$$
over \(G_E\), with \(F_{\mathfrak c}\) a free pro-\(p\) group of rank \(\mathfrak c\), not just its abelianization.

## Freeness and rank of the kernel

For a connected affine scheme in characteristic \(p\), the maximal pro-\(p\) quotient of its étale fundamental group is free pro-\(p\); see [Katz, Lemma 1.4.3 and §1.4.4](https://web.math.princeton.edu/~nmk/old/locglobalrep.pdf#page=12). The cohomological input is the affine Artin–Schreier vanishing in degrees \(\ge2\), not a smoothness or finite-type assumption. Both schemes here are connected because their rings are domains. The established injection \(E/(F-1)E\hookrightarrow R/(F-1)R\) identifies with injection on continuous mod-\(p\) characters. Hence the map \(G_R\to G_E\) is onto: a proper closed image lies in a proper open subgroup, and then in an index-\(p\) open maximal subgroup, whose character gives a contradiction. The projectivity of the free target gives a continuous section.

The closed-subgroup theorem for free pro-\(p\) groups makes \(N\) free pro-\(p\) ([Ribes, Corollary 3.9 / Ribes–Zalesskii reference](https://math.uni.lu/wiese/galois/Ribes-3.pdf)). Restriction of mod-\(p\) characters to \(N\) has kernel exactly the characters pulled back from \(G_E\). Thus the relative character quotient, of dimension \(\mathfrak c\), injects into \(H^1(N,\mathbf F_p)\), giving the lower bound on its free rank.

For the upper bound, \(R\) has cardinal \(\mathfrak c\). A finite étale algebra has a finite presentation over \(R\), and the finite groups, their actions on such algebras and their finite geometric fibers give at most \(\mathfrak c\) pointed finite Galois covers. Hence \(G_R\) has a topology with a basis of size at most \(\mathfrak c\), and so does its closed subgroup \(N\). A clopen in \(N\) is compact and is a finite union from such a basis; there are at most \(\mathfrak c\) clopen sets and therefore at most \(\mathfrak c\) continuous mod-\(p\) characters. The rank of a free pro-\(p\) group is the vector-space dimension of these characters. This gives the exact rank.

## One simultaneous nonabelian quotient

Choose \(\mathfrak c\) independent relative mod-\(p\) characters and lift them to characters of \(G_R\). Their restrictions to \(N\) are independent. The induced continuous map
\(G_R\to\prod_{\mathfrak c}\mathbf F_p\) therefore restricts to a surjection on \(N\): every finite coordinate projection is onto by independence, and the image is compact. Identify the target with the Frattini quotient of \(F_{\mathfrak c}\). Projectivity of \(G_R\) lifts this **one product map** to a continuous homomorphism \(\psi:G_R\to F_{\mathfrak c}\). The image \(\psi(N)\) is closed and is onto modulo the Frattini subgroup; it must be the whole group by the same proper-closed-subgroup test. It follows that \((G_R\to G_E,\psi)\) is onto the displayed product. The claim that \(G_R\to G_E\) splits does not assert a section of this product map.

In particular one can prescribe \(\mathfrak c\) finite \(p\)-groups, lift a finite generator set for each into its own coordinates of a free generating family of \(F_{\mathfrak c}\), and obtain all the corresponding connected marked covers jointly independent from each other and from the scalar pro-\(p\) tower. Concretely, every finite subfamily together with every finite scalar \(p\)-quotient gives the full direct-product quotient. This uses continuum many independent characters but does not conflate the group with a direct product. It is an ordinary algebraic étale statement about the curved model, not the full profinite fundamental group or a transfer to the normed chart.
