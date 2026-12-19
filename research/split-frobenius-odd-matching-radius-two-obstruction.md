# Odd matching saves coordinates in the split Frobenius obstruction

The [two-weight construction](split-frobenius-binary-hypercube-no-finite-helly-number.md) gives a genuine obstruction on k(k+1)/2 coordinates. For **every odd k≥3**, the following overlapping-star construction uses only **(k²+1)/2** coordinates. It also gives a parity classification for the restricted radius-two model with the origin included.

## Construction

Name one direction h. Choose a perfect matching π on the remaining k−1 directions. The coordinate set X contains
1. the origin;
2. every unit vector e_i except e_h;
3. every weight-two vector except the pairs belonging to π.

For each selected prime i use its bit partition. The selector dictionary still gives axis edges: it only needs one j-block that meets both i-blocks for each i≠j, not all four bit pairs. If i≠h, the two coordinates 0,e_i share the zero j-bit. If i=h, use 0,e_h+e_s where s is different from h,j; this weight-two vector is present. Thus all selectors are exactly the coordinate projections onto available edges, and commuting families correspond to common stars as before.

The origin has every direction except h. The unit vector e_i, i≠h, has every direction except its matched partner π(i): its edge back to the origin is present. Weight-two vectors have at most two directions (down), so none is a full star. Each missing direction has its own witness, and no full family glues. The count is 1+(k−1)+binom(k,2)−(k−1)/2=(k²+1)/2. This gives 5, 13, 25 and 41 coordinates at k=3,5,7,9 respectively; the general proof does not claim a global minimum.

## Why a matching is forced in the radius-two model

Assume k≥4 and X is contained in the radius-two Hamming ball about an included origin, and that every proper family of axes fits a star but the full family does not. At a weight-two point at most two axes are available, so all k witnesses of degree k−1 must be at weights zero or one. They must be distinct (one such point has exactly one missing direction). There can be at most k−1 unit vectors, since the origin cannot have all k neighbors. Therefore there are exactly k−1 unit vectors and the origin is their remaining witness; let h mark the absent unit vector. For each i≠h the unique missing axis is not i (it can return to the origin) and not h (the missing axes of the k witnesses must be distinct, and the origin already misses h). For i,j≠h, the absent point e_i+e_j makes i miss j and j miss i simultaneously. The absent pairs are therefore exactly a perfect matching on k−1 labels. This forces k odd and all other weight-two points, including those using h, to be present.

There is no radius-two witness with an included center for even k≥4. The two-weight construction for even k leaves out the origin, so it does not contradict this restriction. This isolates an actual odd/even geometry at the chosen marked boundary, without inferring a parity law for all split orders.
