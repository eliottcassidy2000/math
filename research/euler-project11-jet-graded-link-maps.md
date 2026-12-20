# The p-links between the three graded z-modules are explicit

In [the three-grade action theorem](https://github.com/eliottcassidy2000/math/blob/40987deb4d48b046969bb50b885e349e52b0d1d3/research/project11-jet-thickness-graded-shift-action.md), let f=F_p[z]/z^q and let N̄ act on f³ by the marked triangular nilpotent matrix. All three grades and their inter-grade maps induced by multiplication by p have a common intrinsic form:
    
    G_0=f³/im N̄,
    G_1=f³/(ker N̄+im N̄),
    G_2=f³/ker N̄².

The map G_0→G_1 is the natural quotient, while G_1→G_2 is also the natural quotient on the same named coordinate representative. Indeed ker N̄+im N̄⊂ker N̄² since N̄³=0. The first two identifications are the graded-action result. For the last, multiplication by p² in the integral jet sends a vector represented by (x_1,x_2,x_3) to z^(2a)x_3 e_1, with e_1 killed exactly by p. That agrees with the effect of N̄² on the mod-p representative, proving the last identification and compatibility of the second map. Thus the joint p,z action on the *associated graded with links* is one chain of quotients, even though independent Jordan bases of the grades can obscure the maps.

More explicitly, the kernel of the first link is the marked image of ker N̄ in f³/im N̄. The kernel of the second link is ker N̄²/(ker N̄+im N̄); in the named presentation for G_1 from the graded-action note, it is obtained simply by forcing the third-coordinate generator to have length (q−2a)_+ and removing the entire second-coordinate generator. For q≤2a the second link is zero; for q>2a the third coordinate is sent to the generator of [q−2a].

These links are not a reconstruction of the integral extension between grades: distinct filtered modules could have the same graded chain. They keep more than the unordered block lengths at each depth, without selecting separate rank bases.
