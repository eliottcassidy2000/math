# Removing the fixed-target restriction: disjoint Collatz branches at every large clock

Follow-up to the [adjacent-shell crossing construction](https://github.com/eliottcassidy2000/math/commit/565b58421a497c58d5b6c4cec2f75685ca02812b). A balanced meeting at clock $m$ means equal counts of odd shortcut letters as well as equal endpoints, with the sources in consecutive dyadic shells.

For **every** sufficiently large $m$ and **every** $3\le Y\le(\log m)/100$ with $Y\equiv2,8\bmod9$, there are
$$
 \gg \frac{\beta^{2m}}{Y\sqrt m},\qquad \beta^7=\beta^2+\beta+1,\qquad\beta>1,
$$
such pairs first meeting at $Y$, with an **absolute** implicit constant. Moreover each path is simple through the meeting and the two paths have no earlier common vertex, even at different times. Thus arbitrary finite prohibitions on *repeated visits* cost nothing here. This is not avoidance of the prohibited sites themselves.

For fixed eligible first targets the exception $Y=2$ is necessary. An odd final predecessor must be 1, and its predecessor can only be 2. A first meeting across shells takes at least eight steps, so the lower branch necessarily visits 2 before the endpoint.

## No return and no lateral intersection

In the linked construction, the lower branch backwards begins
$$
 Y,\quad v=(2Y-1)/3,\quad 2v,\ldots,\quad (2^j v-1)/3,\qquad 5\le j\le10 .
$$
Here $Y>2$ gives $Y/2<v<Y$, hence $2v>Y$ and $(2^j v-1)/3>Y$. All further blocks have length at least 2, so on input $u>Y$ the block exit is at least $(4u-1)/3>u$ and intermediate doublings also stay above $Y$. The upper branch has initial length at least 6 and likewise every predecessor is above $Y$. Neither path revisits $Y$. Any repeated vertex along one path or collision of the paths at different clocks would give an earlier occurrence of $Y$ by following the shorter remaining segment from the common vertex. A common vertex at equal clocks is impossible by the opposite final parities.

## Counting a moving window without a discrepancy theorem

It suffices to replace the fixed-target rotation step in the linked proof. The admitted odd counts $q$ in $|q-2-m/\mu|\le\sqrt m$ must satisfy
$$
 Y-1/4<3^q/2^b<Y-1/8
$$
for some integer $b$. For the rotation $\theta=\log_2 3$ this cuts out an open arc of length
$$
 \delta=\log_2((Y-1/8)/(Y-1/4))\ge 1/(8Y\log 2).
$$
For large $m$ the resulting $b$ is positive and below $m$ uniformly since $\mu>5$ is fixed and $Y\le\log m$.

Let $H=\lfloor\sqrt m\rfloor$. Dirichlet approximation gives a reduced $a/v$, $1\le v\le H$, with $|v\theta-a|\le1/H$. The integer separation $|3^v-2^a|\ge1$ and $|1-2^{a-v\theta}|\le2/H$ imply $v\ge\log(H/2)/\log3$. In any block of $v$ consecutive indices, the phases differ from a translated full $v$-grid by at most $1/H$. Hence at least $v\delta-2v/H-1\ge v\delta-3$ hits occur. With the displayed cap on $Y$, $v\delta>6$ for all sufficiently large $m$. Tiling the central window with complete blocks covers at least half its length. Thus there are $\gg\sqrt m/Y$ admissible odd counts, uniformly in $Y$. The two ranked-list bounds in the linked proof are independent of the target, giving the conclusion.

**More generally**, the proof only needs $v\delta\ge6$ for a good approximation as above. If $\|v\theta\|\ge c v^{-A}$ for all positive $v$, it reaches $Y\le c' m^{1/(2A)}$ for small enough $c'$ depending on $c,A$. No such input is needed for the logarithmic result.

For a prescribed non-first endpoint $y\ge3$ prime to 3, use $Y=2^{d(y)}y$ and clock $m-d(y)$ as in the linked proof whenever $Y$ satisfies the cap for that clock. The shared suffix of halvings is then the **entire** intersection: below $Y$ that suffix lies at or below $Y/2$, whereas the only earlier value below $Y$ was $v>Y/2$. These are incoming constructions and do not imply that any given target reaches 1.
