# Pairwise K4 overlap reports miss a third Sierpiński sheet

The [four-vertex Hamilton gate](https://github.com/eliottcassidy2000/math/blob/1f8974d364ec6b613dd4fe65cae2d104edcc4e3b/research/k4-hamilton-xor-and-rule90-sierpinski-overlap.md) reads a two-mask intersection exactly. The entire pairwise mass table, even with named pairs, cannot reconstruct the XOR of three literal Rule 90 impulses.

In sheared coordinates put \(P_t=\{j:j\subseteq t\}\) (sheared shifts are half the physical distance). At \(t=11\), \(P_t=\{0,1,2,3,8,9,10,11\}\). Compare three translates with shifts \((0,3,5)\) and \((0,3,11)\). Each support has size eight. Both have pair sizes \((2,1,4)\) in order \(01,02,12\). The former triple intersection is empty, whereas the latter is \(\{11\}\). Thus the XOR masses are respectively 10 and 14. This is the first time for an ordered pair-count collision with different triple counts among triples at one time having positive pair overlaps; direct enumeration below.

Even fully uniform pair counts can fail: at \(t=43\) use \((0,3,6)\) and \((0,6,30)\). Each support has size 16, all pair masses are four, but the triple masses are zero and two. The XOR masses are 24 and 32.

Pointwise, \(a\oplus b\oplus c=a+b+c-2(ab+ac+bc)+4abc\). The missing statistic is the named third-order read. The four-vertex switch can read it: first retain the **sitewise** bit \(ab\), then feed it together with \(c\) to a second copy of the gate. Aggregating each pair first destroys exactly the input this step needs. This separates what a Bott sign parity can transport from the information in a physical comparison.

The two examples persist under arbitrarily large scaling. Put \(t'=t+Lv\) for \(L\) a power of two exceeding \(t+\max s_i\) for the shifts \(s_i\) used. Then \(P_{t'}=P_t+L P_v\); no translated low block overlaps another high block. Every intersection mass and each XOR mass scales by \(2^{\operatorname{popcount}(v)}\).

This is a finite parity and overlap result, not an assertion about absolute descent or prime-gap heights.

```js
function P(t){const S=new Set();for(let j=t;;j=(j-1)&t){S.add(j);if(!j)return S;}}
function m(t,a,b){const S=P(t), c=s=>[...S].filter(x=>S.has(x-s)).length;return [[c(a),c(b),c(b-a)].join(),[...S].filter(x=>S.has(x-a)&&S.has(x-b)).length];}
for(const [t,a,b,c,d,k,p,q] of [[11,3,5,3,11,"2,1,4",0,1],[43,3,6,6,30,"4,4,4",0,2]])if(m(t,a,b).join(";")!==[k,p].join(";")||m(t,c,d).join(";")!==[k,q].join(";"))throw Error("collision");
for(let t=0;t<11;t++){const S=new Map();for(let a=1;a<t;a++)for(let b=a+1;b<=t;b++){const [k,n]=m(t,a,b);if(k.split(",").includes("0"))continue;if(S.has(k)&&S.get(k)!==n)throw Error("earlier collision");S.set(k,n);}}
```
