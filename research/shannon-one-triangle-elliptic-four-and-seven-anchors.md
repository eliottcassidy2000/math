# One triangle count, four anchors for trace and root count

There are two improvements on [Euclid's q+13 fixed-size construction](https://github.com/eliottcassidy2000/abstract-structures/blob/569239f1e15c7bfba6341bde72d46a13d5882434/abstract-concepts/elliptic-one-triangle-count-three-anchors.md). With **q+4** vertices one count suffices at every odd field size if the encoder may choose its anchor wiring using the root count, but not using the trace or positive count. With **q+7** the wiring is entirely uniform: every cross arc depends only on the color of its one field endpoint and the fixed anchor type, with no dependence on the global color counts. No optimality for these models is claimed.

Write r∈{0,1,3} for the number of roots and k for the number of nonzero square values of the separable cubic over F_q. The Frobenius trace is a=q−r−2k and |a|≤2√q. Use any regular tournament on the field shore. A single anchor beating a subset of size s contributes s(q−s)/2 directed triangles with two field vertices. Two complementary anchors contribute k if the complement anchor beats the positive anchor, and q−k in the reverse direction. Both identities concern cyclic triangles; any triangles internal to the anchors add their known baseline.

## Four anchors, root-dependent wiring

For q≥19, use the following recipes (unused anchors are transitive sinks dominated by everyone):
- r=3: one anchor beats the positive sites. The excess count is k(q−k)/2. The curve has full rational 2-torsion, so 4 divides 1+2k+3, hence k is even. Since q is odd, the reflected k↦q−k has opposite parity.
- r=0: two positive anchors, one complementary anchor beating both. The excess is 3k(q−k)/2+2k. Distinct k cannot collide because the slope equality would be 3(q−k−k′)+4=0.
- r=1: one positive anchor and three complementary anchors. The positive anchor loses to two and beats the third. Choose all anchor arcs as a total order with the positive anchor third. The excess is 2k(q−k)+k+q. Equality at unequal k would require 2(q−k−k′)+1=0.

The r=3 band is at most q²/8. The r=0 band lies between 3q²/8−q/2−2√q and 3q²/8+q+2/3, by writing k=q/2+t and |t|≤√q. The r=1 band is at least q²/2−q/2−3√q−1 because |t|≤√q+1/2. These bands are strictly increasing in the listed order for q≥19. In particular the last gap is bounded below by q²/8−3q/2−3√q−5/3, positive at 19 and increasing thereafter.

Small-size certificate: each entry is (four masks, orientation word), in r order 0,1,3. The mask sets are positive=1, root=2, negative=4, with bitwise union. In the orientation word use lexicographic pairs 01,02,03,12,13,23 from least significant bit, and reverse i→j exactly when its bit is one.

~~~js
const recipes={
 3: [[[0,0,0,1],0],[[0,0,0,1],2],[[0,0,0,0],4]],
 5: [[[0,0,0,1],0],[[0,0,0,1],2],[[0,0,0,1],7]],
 7: [[[0,0,0,1],0],[[0,0,1,1],2],[[0,0,0,1],2]],
 9: [[[0,0,0,1],0],[[0,1,1,1],2],[[0,0,0,1],20]],
11: [[[0,0,0,1],0],[[0,1,1,1],1],[[0,0,0,1],2]],
13: [[[0,1,1,1],1],[[0,0,0,1],0],[[0,0,0,1],5]],
15: [[[0,1,1,1],1],[[0,0,0,1],0],[[0,0,0,1],2]],
17: [[[0,1,1,1],1],[[0,1,1,1],3],[[0,0,0,1],0]],
};
for(const [q0,rows] of Object.entries(recipes)){
  const q=+q0, seen=new Set();
  rows.forEach(([w,o],idx)=>{
    const r=[0,1,3][idx],A=Array.from({length:4},()=>Array(4).fill(0));
    let s=0;
    for(let i=0;i<4;i++)for(let j=i+1;j<4;j++,s++)
      if((o>>s)&1)A[j][i]=1;else A[i][j]=1;
    for(let k=0;k<=q-r;k++){
      if((q-r-2*k)**2>4*q || r===3&&k%2)continue;
      const sizes=[k,r,q-r-k],count=mask=>sizes.reduce((z,v,i)=>z+((mask>>i)&1)*v,0);
      let c=0;
      for(let i=0;i<4;i++){
        const n=count(w[i]); c+=n*(q-n)/2;
        for(let j=0;j<4;j++)if(A[i][j])c+=count(w[j]&~w[i]);
        for(let j=i+1;j<4;j++)for(let l=j+1;l<4;l++)
          c+=A[i][j]*A[j][l]*A[l][i]+A[i][l]*A[l][j]*A[j][i];
      }
      if(seen.has(c))throw Error([q,r,k,c]);
      seen.add(c);
    }
  });
}
~~~

## Seven anchors, globally uniform wiring

Take three positive-only anchors and four root-only anchors. Orient eleven of the twelve cross-anchor pairs positive→root and the last one backwards. Anchor triangles contribute a fixed known count. The remaining excess is

    F(k,r)=3k(q−k)/2 + k + 2r(q−r) + 11r.

The coefficient of k comes from the one backwards pair. Given r, injectivity in k follows from 3(q−k−k′)+2≠0. To obtain r without any side report put B=3q²/8+q/2 and u=r+a. Then F=B+2rq+11r−2r²−u/2−3u²/8. The last two terms are at most 1/6. The minimum for r=1 minus the upper bound for r=0 is at least q/2−(5/2)√q+65/8−1/6, positive for every q (complete the square). The minimum for r=3 minus the upper bound for r=1 is at least (5/2)q−(11/2)√q+23/24, positive from 5 onward. At q=3 the three output sets are {0,3,4,5}, {15,19,20} and {33}; they are disjoint even without the parity restriction for r=3.

The output is one **unlabeled** count on a known-size board; construction uses no trace oracle. The inequalities use the Hasse band for actual elliptic curves, not arbitrary three-color words.
