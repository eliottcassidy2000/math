# A shortest nonwheel driver return has length five, sharply

The [four-step wheel classification](https://github.com/eliottcassidy2000/math/commit/daa0aa88ac353b1d3624ba0233c98415001fc09b) excludes nonwheel paths through length four. The following nine-vertex K4-free example attains five as a shortest ordinary-dual return, not merely as a path with a shorter shortcut.

Use edges uv ux vx uy vy ua xa xb ab ay by vb uz vz ur yr vs xs. The complete triangle list is uvx,uvy,uvz,uxa,uya,uyr,vxb,vxs,vyb,xab,yab. A direct adjacency check shows no K4; the maximum vertex degree is 6, and precisely uv,uy,vx have at least three pages (each exactly three). Delete adjacency through these three drivers. From the page uvx the successive distance layers are:
```
0: uvx
1: uxa
2: uya, xab
3: yab, vxb
4: vyb
5: uvy
```
Here uvz, uyr and vxs are isolated in the remaining ordinary dual. In particular the route uvx→uxa→xab→yab→vyb→uvy is shortest and changes hub. The two potential same-shore wheel shortcuts are physically sealed off: uy and vx are themselves drivers through the extra r and s pages. Removing only those two extra pages opens the short paths. This is an example with three interacting drivers, not a proof that auxiliary high edges are necessary in all shortest nonwheel examples.

Archive roles: the Collatz marked first-hit work distinguishes a path length from a shortest return; the seven-square private-chord analysis suggests charging the two shortcut spokes rather than the central path; the Hall named-port compiler records that making a spoke exceptional affects two constraints at once. This extends Shannon's four-wheel discharge by providing a concrete next case, not by claiming it is already reducible.
