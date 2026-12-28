# At even order every vertex moves in a three-level neutral component

Let a tournament's score multiset have exactly the three consecutive scores k-1,k,k+1. A legal move is reversal of one arc that preserves this multiset. Fix any connected component of the labeled move graph. Its **exchange graph** has edge uv if a legal move on uv occurs somewhere in that component.

**Theorem.** At even order the exchange graph of every component is connected on all the vertices. At least one vertex in every component attains all three scores. This does not assert that the move graph itself is connected.

## Two basic observations

Moves are exactly swaps across an arc pointing from a score one higher to a score one lower. Thus each vertex's attained score set is an interval. Exchange components are independent: the arcs between them never change, and a move inside one depends only on its internal arcs and its fixed outside contributions to scores. Projecting any path to its moves inside one exchange component still gives a legal path, with the rest of the board held fixed. Consequently attainments in different exchange components can be combined independently.

Across two distinct exchange components, if one endpoint can be one score higher than the other, the fixed arc must point toward the higher endpoint. If both directions of a unit difference can be attained, no such separation is possible.

## Some vertex must have the full interval

Assume no vertex attains all three scores. Let B be the vertices with interval {k-1,k}, A those with {k,k+1}, and L,Z,H the vertices fixed at k-1,k,k+1. A move between A and B is impossible, since it would give one endpoint a score outside its interval. In particular the two types are in separate exchange components, and B points to A, by combining attainments. Against L both types lose; against H both types win; against Z, B wins and A loses. If both types are nonempty, the average score on B minus that on A is at least (|A|+|B|)/2 + |Z|, by summing internal arcs and the fixed cross arcs. But the difference must be negative: every mobile type has both scores occurring in the component, and its number at each score is conserved. Contradiction.

If only A is nonempty, its external wins come exactly from H. If Z is nonempty, Z beats A and H and loses to L, so the average score on Z exceeds that on A by (|A|+|Z|)/2. This contradicts the fact that Z has score k and A has average >k. With Z empty, put a=|L|, b=|A|, c=|H|. The two internal scores on A must split equally (the internal mean is (b-1)/2 and lies strictly between the two adjacent integers), so k=c+b/2-1 and b is even. Summing all scores gives (c-a)(n+2)=a+c, which is impossible because 0<a+c<n+2. Converse handles only B. If neither type occurs the board is isolated, [impossible at even order](https://github.com/eliottcassidy2000/math/commit/1a5661b3fab6140ca60815067ba243ef37b4bfca).

## The full interval forces one exchange component

Let v attain all three scores. Any other mobile vertex, or any vertex fixed at k, if outside v's exchange component, could be one step above or one step below v by independence. Thus all mobile vertices belong to one exchange component W; the other vertices can only be frozen lower or upper vertices. Denote their sizes by a,c, and set b=|W|. All frozen low vertices beat W and W beats all frozen high vertices, because every member of W can attain the middle score. Let l,h count low and high scores in W; both are positive, and there is at least one middle score. Its mean internal score gives

    k = c+(b-1)/2-(h-l)/b.

Since k is an integer and |h-l|<b we have |h-l|/b <= 1/2. Summing globally now gives

    (c-a)(n+2)/2 = (a+c)(h-l)/b.

The right side has magnitude <=(a+c)/2 < (n+2)/2. Hence a=c. If a+c>0 then h=l and the internal mean equation forces b odd, hence n odd. At even order a=c=0, as required.

This generalizes the three-block obstruction from the order-eight investigation: no frozen vertices remain, even when there was no assumed block architecture. It leaves open two separate move components whose exchange graphs are both connected.
