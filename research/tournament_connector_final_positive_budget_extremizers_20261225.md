# Connector extremizers at the final two positive budgets

2026-12-25. Completes [full-star rigidity through s<=n-4](https://github.com/eliottcassidy2000/math/commit/13339bf0a9c36528fc7979b0bc0dfea972f077cd), using [Parmenides's full minimum theorem](https://github.com/eliottcassidy2000/each-problem/commit/00a1a239b587784923ccfaa5bd8c39b838a1b4e7) and independently matching Lagrange's insertion-equality analysis.

For n>=7 let m=n-1+s. For s=n-2, EVERY minimizer again contains a complete in- or out-star, with residual missing arcs pairwise incompatible. For s=n-3 the minimizers consist of those star-based examples, PLUS exactly the following three deletion types (and their converses):
1. All arcs incident to one vertex v except the two opposing arcs to one named neighbor w.
2. Two vertices a,v each retain only ONE outgoing arc, both to the SAME third vertex c; all other arcs present.
3. Two vertices a,v each retain only ONE outgoing arc, to EACH OTHER; all other arcs present.
In particular the exceptional no-full-star budget is exactly s=n-3. Type 1 is self-converse as a deletion pattern; 2 and 3 also admit their reversed forms.

Each type deletes 2n-4 arcs and leaves exactly 2(n-2)! Hamilton paths. For type 1 v must be one endpoint with w the neighboring vertex. For type 2 one of a,v must be last (both cannot have the same successor c), and the other must be followed by c; either case has (n-2)! orders. For type 3 both a,v must occupy the final two positions in either order. The standard star construction attains the minimum too.

## Necessity at s=n-3

Use the equality degree constraints from the earlier proof: there exists v of missing incidence k>=3 because average missing incidence exceeds 2, and the strict insertion/endpoint inequalities leave only k in {n-2,n-1,n,m}.

If k=n or m, equality in the endpoint-only count requires no internal path through v. The remaining graph has m-k<=n-4 deletions. Any available internal triple a->v->b with distinct a,b gives a valid path by contracting the triple, because each remaining forbidden arc can delete at most (n-3)! out of (n-2)! orders. Thus there cannot be a distinct allowed incoming/outgoing pair. With k=n there are n-2>=5 available incident arcs; this forces a full star. With k=m exactly two incident arcs remain, so either there is a full star or the two arcs are opposite to the same neighbor, type 1.

If k=n-1, exact insertion equality requires all distinct cross pairs a->b with a in I (missing a->v) and b in O (missing v->b) to be deleted in G-v, by the same forced-block union bound as in the earlier proof. There are s=n-3 missing arcs in G-v. If I or O is empty a full star is obtained. If both are nonempty, |I|+|O|=n-1 and |I||O|-|I intersection O|>=n-3. For n>=7 equality forces one set singleton and contained in the other (if both sizes>=2, then a(b-1)-(a+b-2)=(a-1)(b-2)>0). By reversal suppose I={a}, O contains a and n-3 other labels. The entire residual bank must be a->b for b in O except a. The only remaining out-neighbor c outside O is common to a and v: v loses all outgoing edges to O; a loses its outgoing edges to v and O minus a. This is type 2.

If k=n-2=s+1, equality in the smaller graph's first-range union bound forces G-v to have a complete out-star at w (reverse the graph if needed). If w->v is deleted, we have a full star. Otherwise k(w)=n-2 or n-1. In the k(w)=n-1 case the previous paragraph gives the possibilities. In the remaining case both directions between v and w survive. If there is any available v->b with b distinct from w, the forced triple w->v->b can be completed to a Hamilton path: contracting it leaves all arcs between remaining sites freely available, all deleted arcs touching v moot, and all old missing arcs out of w already avoided. This path is entirely omitted by the insertion lower bound, since deleting v makes the forbidden adjacency w->b. Thus equality forces v to have no outgoing arc except v->w. Its k=n-2 deletions are then exactly those out-arcs. Together w and v retain only their mutual outgoing contacts; type 3.

## Necessity at s=n-2

The strict degree constraints now leave only k=n-1,n,m. For k>=n use the same endpoint-only equality argument. At k=n there are n-2 available contacts, and remaining forbidden arcs m-k=s-1=n-3 cannot exhaust all (n-2)! permutations of a prescribed internal triple. Hence absence of an internal triple gives a full star. At k=m just one incident contact survives, immediately forcing a full star.

For k=n-1, the smaller graph has n-2 missing arcs and thus a full out-star centered at some w, up to reversal. If w->v is missing the full star survives. If w->v survives, then k(w)=n-2 or n-1. The first case is ruled out by the degree constraint (3<=n-2=s). So v->w is deleted and w->v survives. If any v->b with b distinct from w survives, the internal path through w->v->b exists by the exact same contraction argument, omitted by insertion and giving a strict surplus. Hence every v-outgoing arc is absent, a full star at v.

The residual incompatibility classification in the full-star cases is exactly as in the earlier theorem. This completes all positive middle-budget extremizers at n>=7; zero-path deletion sets at m>=2n-2 and smaller n are separate.

The structural lesson is that equality forces the forgotten shortcut itself to be tested; a deleted vertex with a surviving internal path can expose a strict surplus that the insertion bound cannot see. The exceptional budget is a precise local bottleneck, shared-successor or two-terminal contact, not merely a coincidence in the minimum count.
