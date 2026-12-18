# Ten adaptive prime checks correct two lies through exactly 34 native determinant bits

This extends the [nine-check capacity 22](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0a80dfb40e26616df777379822c06f7ec5002ee0/sources/split-witt-determinant-two-lie-nine-check-capacity.md). **Ten fresh adaptive parity checks suffice for 34 native bits, and cannot suffice for 35. They are therefore optimal throughout 23–34 native bits.** The first queried parity uses bits 0 through 17. By the same fresh-prime construction as before, every selected parity can be queried at a new physical prime; selecting the same Boolean function on two occasions does not reuse a prime.

## Lower bound

Fix the native report and translate it to zero. The true vector is one of the zero vector, the n units, or the binom(n,2) unordered pairs. They have respectively two, one, or zero errors left. Every candidate needs its distinct legal answer paths under a binary adaptive policy. With r additional questions, pad early terminal paths by deterministic questions and keep the output unchanged, so the sphere count is
```
1+r+binom(r,2) + n(r+1) + binom(n,2) <= 2^r.
```
Two different true candidates cannot share one answer path; for a single candidate, choosing different positions to flip produces different paths by the first differing choice. At r=10,n=35 this gives 1036>1024; at n=34 the left side is 991. The prior exact obstruction at n=23 for nine checks completes minimality over 23–34, using truthfully known padding coordinates for monotonicity.

## Independently replayable certificate for 34

Encode a question by a base-36 integer bit mask. The following array is a binary heap with the root at index 1 and children 2i,2i+1 for reports 0 and 1; the first token is slot 1. A dash denotes a terminal or unvisited slot. The finder used reply-history coordinate symmetries, weighted-volume pruning and reproducible sampling of deep query masks. The following check does not use the finder, its pruning, or any success counts as assumptions. It follows every legal lie pattern for each candidate and checks that every terminal has one identification.

```js
const packed = `
5m9r 3y22j9b hr4e87 409zjun 42hvztb 3gfsd14 7en06kf 6o1g6jd 3w78z85 4t7bm5s 3tnhxqf ln837i zlj20l 4qq6bxj 94p2u0 1y49fzd 2d49b4m 6cpc3ra
1uj46zm 3it0gvk 71nfec0 3yc3g1s 6ripqf7 4h2jrs3 3f73agt 4fx6nrh 2gx5vbg 4c33a5a 3cksvip 7xx2hp 5viqii 1lo5thm 24hh5fe 42ntjc6 2txc617 4pxv2fm
6hfd4b8 1a2wpis 3c1e2q1 2e5tpnk 27x0u8 dbh7sg 5vzjfkw vby0w dr3ls 4tphedh 3xdgd8g 5fh4278 4dbm1jl mc3mlc 4kjbz58 hssild 1h9wxxm 214ye
5fgioy3 4oct46d ciuqpd 4tufv2 w29e v0qli 3eobi3 4uh0wk 2wibf6 11ya29s yf84lf 1sxqw8 2d1sop0 1js3dog 4d3n8fv 223ggf7 s681kw 1r4im4p
6jnv9l0 kbznob 18e9xzo 16rj4yo ofsdc4 261sow1 24mbh24 3r1gw 2chl268 5fc7shs 9hc 4ge8pow dblfq8 43m47b4 4ih0rk 1gfv9k 3lyxoo 6plog
18zrc 4xnbcox 42izbpe 1vf9h 3zgoikm 2053xk0 jz8xhg op31my 2hcdipy 95qae6 7wi 4ftlt6p 3gfynm6 2yma7td 1z5ci78 2yjo7b4 pznk 4xku94g
3y2841c 4xnx1f5 bakq 4wjdse9 dqju3u puujz2 47ssvvt 17cqmf4 6yyudc dbnk1h 2iyqo r1yww 5v2ao 178d9c 4j9afl cvzi9 4tnvig baci0g
nk37k 27wr28 kb4lc m8cgsg zkl2o7 2rvym8 mh34w 27z0nww o00vpc 11vgkqo i2v75s 65mhpf 4ih16s 2i8b5v eo5nk 1z6f9j4 1lpqj28 a8748
hyrpj5 i51uyo 2bcjtc 3y5194y 1z142dc 4ftwck 18h09hd 5orodc 11qgts1 90mszq 3vubde 8x1ond 25s9xjc 4fu7m0 2412d5g zik474 3y2884w 1o9g74
4ktaxs 1z19o8w zik2kg e80 38w 3y2d1qo hra0w0 hrbf4w 4g 3z7rdhs 44pzrpc 4xks51c 2ilmo 2rvxts 13ydjc u2zuw tys5c 3zq6dj4
1pszk 68sg0 2i5ts s3cw qq29s4 k4t1c 4gyoea paa 1kw01 2pt0veo ab08y hs 2hwdv34 40f629x k0lc0 hrbi89 9zy0x k0ldv
2hwcj7o 9zn5s5 o 90 3y285j4 75ritcg 6f5 zik1lw 4fu7eo 6euxs08 2yjtwd1 1z19og4 3y519mo zik2kg dfk eg 2t54 7wg0
zik13k 3y2874g 3y2840w 5x3ca81 5x3f5iq b8oy 20 tzibl 42i1m5c b3mpag 46y25a8 jzrd4 ephe2o 13zt5t 29tl7c 2052ozk 148d4sg buq0
4r24hs g3jhu8 37fxt0g 27zkea 2fegjk gehz7 3avds 8fgi 5bs0w 157i4h 5mas ba4k 8vn1yo 1bswo a5xw1 2hwqw 5b1a8 b8md4w
lg7yo 295p8y nq5jc - 27wr28 4zsow whds0 1ekg 295p8g 5m9u 152bwn5 zik0zk 2rvxts cnc 16g9vm 1z1qj28 2kpht 1y8e90
2ld7da8 2t4w jzcdts 18y68 hrncw0 1vf9d 4fti5u 3y4vmrk 23gxl3o 34dj5 2s76dc b3uzuq ldrb4 1r7o 2yjo9a8 9zlds0 8vr7y8 2t4w
9zle0 w qn89a9 1dxz44 2hwcg 40a4vv6 n01w 9zldu 2aenlt 3ajk e8 3y283y8 3y2jchs 8vn1ts 8vn08x zik2kg iv8eg0 ao
50jk2 dggb28 4zt3a 3wmeps ib97k2 8vn7cx zjt2bs i21pmw 4l4jcw 19irw1s 4fti4g 23gxk3k 8vsnb8 mh34 zik11c 3k0 19cf4 37k
3zqgwsg g 4kth8g 1zb3ncw 1z141z4 2gsefwg 1kw 2yjo2yo 1kw 9io 3lc 8vnpj4 3ym8q2o hrwhkw e8 4x0g 23xc 8vn08w
4g 5x3c5xc b8k0 27wr2o 28 dbh8g0 zik134 4fti4g 2hwdc 18y680 27wr28 2hwcg0 8 lccnc 9zlds 13ydj4 9zlds 2cwjr4
3y28t8g - 68qv4 2hwcg 7hqmg 19atk 8 mk8w 5m9s zik0zl qmx0qo 1l0 5m9s 1z14hs2 4fz4e8 bxtu 2t4y nm6c
1brb5 6bl 90msxs 42i78cg ba4g cn4 1z142gw f4 iv8e4i 27wr29 fsw zilfnk 1ekg hra0hu hra3nk 9zy0x 4fturl 3ym7ncy
4xktji9 2052fi8 hra0hs 1dxyww cn5 6bm zik0zk w 4ftidg 4zz0i 4xkscu8 zik1s0 9zldu 2t4w 2t4x 4xksuf4 hw9t7o pag
4fti4g 4ftih34 1z1gpho hrh1c1 sk 5n2c 1z14s1s 19ngg 3y2jev4 1l4 35s 1kw 3y28glc hrbgn4 8 pc0 1z16v40 1vfac
5slc w 40 74 3cw 74 1c 5x3c5z4 sh 6f4 zik0zm bbsy 3k g0 1s 35s k2pz4 k0ydc
3z66hk0 8vn3eo 13ydjc 4ztw0 u4eg0 hsiyo2 b3k3yg 8vn3eo 4zsow0 11xc x 8vn0ns jz6yo 74 9zvnl 4ic3uo 16gcow0 b8jm
27x3pc 6nqlts 18zr4 4g0jv4 27wz28 1kx 102j7r8 28avww 2yjqwaq cn4 4zspc 22mtc b8kg 2i2ps klou8 5m9u 1s ea
5mhs 18y9w 13ydj5 mk8w 10 8wvyte 5u6c 8vn09d 4ixvoh 18y68 4h59g0 55i8g 2hx6p 13zs44 chhqg 8qngg q2o 1pzb4
b3jswg kafdc b8xs b8lc a 18z5s yf0g - - - 27wr28 - 13ydj4 jz6rk pa8 - 1ekg 8vn08w
6sq1vk 3k 5m9y - 1 - zik0zk sg 27wr28 1s 8 2hwcg - 35s 27xdjb4 1 18y68 1nxkbk
gutc hra0hs 4zsow - 2t4w hra0hs 1h9znr4 cn4 1k6ps 140hds hra0hs mh34 13ydk1 k4t1e dbgie8 2nj0g 3y283y8 23gxk3o
1s mh34 3k pa8 9zlds 984hz4 2hwcq 18y7k jz79c cn4 5 2yonvnk 6bk mc3bb4 9zr01s 1ekg - -
6bk 5m9s 8 jz6rk - hwl1q8 2hwe9 4 j57zeo 18y68 4ibegw sg 3y283y8 bri8 4 sg 27wr5u 74
hu35ds cn4 2e8 b8jk - 3y283y8 - 4 42icum8 3y283y8 b8jk g 9zlds 3y283y8 1kw e8 4zsow 1zmc6ww
74 13z4e8 2 - 4fz4e8 gw znjts0 jz6rk 5m9s jz6yq iv8e4g sg 8ww4qo 27wr28 1s 5m9s 9zlds 4fti4g
1z141z4 8vn08w 13ydqg 35s - 27wr28 4zsow0 8vn11g zipn9s - mh34 3k 1s 2hwcg 4xs cn4 3y3h24w cn4
fuo 3y2jcow jz6rk 8vn08w - 7xc 4zsow zik0zk 1z141z4 5x3hs74 - sg hra0hs - sg - zik0zk 3k
3k g e8 35s 6c0 hra0hs 8vn08w k20ao 1ekg 1ekg mh34 - e8 8vn08w 74 hrapts 1ekg 4fti4g
- - w 1s 1z141z4 e8 b8jk 2t6o 3y283y8 1ekg 1ekw sg 4fti4g 3y77wn4 pa8 4fti4g - -
3y28t9c 27wr28 13ydj4 jz6rk - 2hwcg 27wr28 - 13ydj4 1eko 18y68 - jz6rk 27wr28 - jz6rk - mh34
4zsow jz6rk 3y283y8 - - 5m9s 18y68 2hwcg - 8 2hwcg cn4 - 2hwcg 35s - mh34 -
mh34 6bk 1ekg mh34 46xv474 5m9s 2t4w 5m9s - 35u 2 mh34 4fti4g bxtu - 2t4w - 35s
n6dd 2t4w 18y68 27wr28 1 hra0hs 8vn08w 43lzzls 3y283y8 6bk ba4i - cn4 3k - 35s w 1ekg
3k 1kw 1 - 3y28740 zikqdc 1ekg k0lc4 - cn4 2 8voetd 35s 2t4w - 4fti4g - 35s
cn4 1s zik11d 35s 13ydj4 - hra0hs 8vn08w 9zldv 1ekg 27wr28 pa8 2 8 zik0zs 35s zik0zk -
1s 6bk - 3y28buo 1kw sg - 3y28t8w 9zldy pa8 - 6bk 2t4w 2t4w pa8 1z141z4 w 4
8 - 4fti4g cn4 8 1z15gjo 8 zik7b5 hra0hs g 4 sg - pa8 - 1kw 2 3y4q0ap
b8jk e8 1kw - 1kw - 1kw e8 sg 1ekg 1kw 8 - 3k hrapts 1z16v48 - mh38
3y283y8 zikq9s 2 74 - w g g - - 74 - 74 1s g 1s - 74
1 1 3y283y8 g 2kphe bev6 3k 1s - 1kw e8 8 - 3k - ib979d 13z3ls 74
e8 6bk 2hwcg 9zy0w 8vn08w 27wr28 18y688 5179s e8 3y2dq82 74 2 g cn4 mnew 9zlds 4ftlds -
e8 74 jzjeo 4fti4g 3y2jcio 8vn6yo mh34 a11j4 tys8w 6bk8 - 35s 1z142rl 13ydj4 pa8 74 zsjny8 4
8 35s 1s cn4 4fux34 1s w 1ekg 3k 3k 1kw 6bk 8vn08w zik0zk jz6rk 27zk7k jz6rk zik0zm
4fti4g 4fu7sw - e8 7hp28 mh34 cn4 2 aaty8 6hvk - 74 mh34 mh34 5m9s - mh34 70xs
b8jk 74 5m9s 4 - 6bk 1 34dts - 35s 4 1 8vn096 - 4 8vn09d - w
mio1 4zsow - 4fti54 2hwcg 4zsow cn4 2hwe8 2ilmp mh34 4 9zlds 4ibeh4 4zsxs 2hzi8 2t4w sg 8
bchs 2t4w 8vn1uo l8hkw 18y68 4zsw0 by80 2t4xs cn4 g 2 jz7k8 - mh34 35s
`.trim().split(/\s+/);
const Q=[null,...packed.map(s=>s==="-"?null:BigInt(parseInt(s,36)))];
const X=[0n], n=34;
for(let i=0;i<n;i++)X.push(1n<<BigInt(i));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)X.push((1n<<BigInt(i))|(1n<<BigInt(j)));
function pop(x){let k=0;for(;x;x&=x-1n)k++;return k}
const leaf=new Map(); let paths=0, padded=0;
function walk(word,j,depth,left){
  if(Q[j]==null){
    if(leaf.has(j)&&leaf.get(j)!==word)throw Error("collision at "+j);
    leaf.set(j,word); paths++;
    const r=10-depth;
    padded+=1+(left>=1?r:0)+(left>=2?r*(r-1)/2:0);
    return;
  }
  if(depth>=10)throw Error("too many queries");
  const b=pop(word & Q[j])%2;
  walk(word,2*j+b,depth+1,left);
  if(left)walk(word,2*j+(b^1),depth+1,left-1);
}
for(const word of X)walk(word,1,0,2-pop(word));
if(paths!==945||leaf.size!==945||padded!==991||Q[1]!==((1n<<18n)-1n))
  throw Error("bad certificate");
```
All masked words fit in 34 bits, so base-36 decoding here has no JS integer precision loss. The verification has 945 distinct terminal paths and 991 after padding, among 596 possible translated native words. The translated answer convention uses the parity of the received native string as a known XOR against each subsequent raw report; it neither assumes native accuracy nor changes the number of lies.

Archive lenses: [binary eighth-wedge class-number parity](https://github.com/eliottcassidy2000/math/commit/14ade7cc652751e830005bca6286b622a94c93) motivates retaining a named parity query rather than counting equations alone; [Mondrian Ferrers middle-strip decision tree](https://github.com/eliottcassidy2000/math/commit/891899a5032c468a823b91f495e97d7406f22c12e) motivates independently traversing every admissible answer branch; [weighted Witt blind sets](https://github.com/eliottcassidy2000/math/commit/569ae775eb6df8e46761d7396395b2817dcfc7e8) separates the available observations from the recovery budget. This is a feedback code for determinant classes, not reconstruction of unknown prime support or full projective gluing.
