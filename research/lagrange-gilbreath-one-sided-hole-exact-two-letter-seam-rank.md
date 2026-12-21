# Exact two-letter seam rank for one hole in the first third

Let D≥3h≥3 and S=[0,D]∩Z minus {h}. For s in S let L₂(s) be the set of two consecutive absolute differences that can start at s in a uniform independent S-menu. The prefix/suffix relation at the two-by-two seam is the union of rectangles L₂(s)×L₂(s). Its fresh Boolean rank is exactly

    D − floor((D−1)/2) + floor((D−h)/2).

The same count is attained by merging existing ports only. [Cauchy's lower bound](https://github.com/eliottcassidy2000/math/blob/a340d6b39a3e4f0b39e02cd7836d54f64503fa9b/research/cauchy-gilbreath-one-sided-single-hole-seam-rank-lower-bound.md) gives the first inequality and conjectured that the remaining reflection pairs merge. The new upper bound has a uniform common witness **t+1** for each such pair s,t=D−s. [Hardy independently obtained the same witness](https://github.com/eliottcassidy2000/math/blob/b141980810d9f0284938b2f2d999591fd5383e13/research/hardy-gilbreath-shore-hole-common-successor-exact-rank.md) by ruling out branches of linear inequalities; the path argument below is a separate direct proof. This is a formal menu result, not a statement about prime gaps.

## Common-witness lemma

Suppose s<t, s+t=D, and δ=t−s<h. Then h<s, t<D−h, and h≥2. Every word in the symmetric difference L₂(s) △ L₂(t) belongs to L₂(t+1). Call the word (a,b), so a path goes from its start to an intermediate at distance a and then a point at distance b. Both reflection x↦D−x and translation by +1 preserve differences. Reflection of a valid path can fail only by hitting h; translation can fail only by moving a point h−1 into h or a point D out of the interval. In all cases t+1 itself is in S. A word accepted at either start has a≤t.

**a=s.** No exclusive word occurs. The intermediate 0 at s reads b except b=h, and the intermediate D at t reads b except b=D−h. At b=h, use intermediate 2s from s and subtract h (the result D−δ−h>h). At b=D−h, use intermediate δ from t and add b (the result lies strictly between h and D). This handles both exceptions.

**a>s.** The only in-range intermediates at s and t are reflected: s+a and q=t−a in [0,δ−1]. For a left-only word, reflect the accepted path to t. Since q≤h−2, the reflected endpoint must be h, and translating gives legal points q+1 and h+1. For a right-only word the accepted path at t must end at D−h, since its reflection cannot fail at the intermediate D−q>h. Translating gives q+1 and D−h+1, both legal.

**a<s, left-only.** Reflect an accepted path from s to t. Its intermediate q is in [1,D−1]; either it or its endpoint y equals h. Translate both by +1. If this fails, the unordered pair {q,y} must be {h,h−1} or {h,D}. If q=h−1 and y=h, the intermediate q can instead read difference 1 by moving to h−2, so t would accept. If q=h and y=h−1, switch to the other intermediate 2t−h=D+δ−h and subtract 1; this too would make t accept. If q=h and y=D, the other intermediate minus b=(D−h) yields δ, again valid. The alternative q=D is excluded by a<s. Thus the translated path always succeeds for an exclusive word.

**a<s, right-only.** In a path from t, one of the intermediate q or endpoint y is H=D−h, or its reflection would give acceptance at s. Translation succeeds unless the other is h−1 or D. As q lies in [1,D−1], this leaves three ordered cases:
- q=H, y=D: at t+1 use intermediate H+1 and subtract b=h, reaching D−2h+1>h.
- q=h−1, y=H: the other intermediate at t is D+δ−h+1. The assumption a<s guarantees it is at most D−1. At t+1 use that intermediate plus 1 and subtract b=D−2h+1, reaching h+δ+1.
- q=H, y=h−1: the other intermediate at t is h+δ. At t+1 use h+δ+1 and add b=D−2h+1. If δ≤h−2, the endpoint D+δ−h+2 is at most D and above h. If δ=h−1, the reflection of the *other* intermediate at t is b, which from s reads b by going to 0. Thus this last exceptional parameter is not right-only.

Every move displayed here uses a first step of length a: reflection sends each of the two intermediates to the corresponding one on the opposite shore, and translation sends it to that at the translated start.

## Safe simultaneous merges

Merge ports s,t for every internal reflection pair with δ<h. An unrelated pair of words that would become newly compatible must sit exclusively on opposite sides of one such pair. The lemma already makes both compatible at t+1 in the old presentation. Pairs sharing an old port were already compatible, and the list of merged blocks is disjoint, so the union of enlarged rectangles introduces no new pair. There are floor((D−1)/2)−floor((D−h)/2) such reflection pairs. None includes the hole, since D≥3h. The D old ports therefore reach the lower bound and give the exact answer. In particular the edge hole h=1 has full rank D, whereas h=2 loses one exactly for odd D.

[Earlier marked-converse work](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keeps the orientation until the loss is certified. Here the upper bound needs a third named old address witnessing every exclusive cross-pair, rather than just counts of reflected words. No orientation quotient on arbitrary tournaments is claimed.

## Direct check

This standalone JavaScript function body checks the common-witness statement through D=72: 852 menus, 3,168 eligible pairs and 58,499 exclusive word occurrences. The finite scan is not used for the uniform proof.

```js
function replay(limit=72){
 let menus=0,orbits=0,exclusive=0;
 for(let D=3;D<=limit;D++)for(let h=1;3*h<=D;h++){
  menus++;const ok=x=>x>=0&&x<=D&&x!==h;
  for(let s=((D-h)>>1)+1;2*s<D;s++){
   orbits++;const t=D-s;
   for(let b=0;b<=D;b++){
    const K=Array.from({length:D+1},(_,x)=>ok(x)&&(ok(x-b)||ok(x+b)));
    for(let a=0;a<=t;a++){
     const L=!!(K[s-a]||K[s+a]),R=!!(K[t-a]||K[t+a]);
     if(L!==R){exclusive++;if(!(K[t+1-a]||K[t+1+a]))throw Error([D,h,s,a,b]);}
    }
   }
  }
 }
 return {limit,menus,orbits,exclusive};
}
return replay();
```
