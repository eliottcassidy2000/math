# Neither second-spill color is ruled out by height alone

**Answer to the height-filter question.** In the [two-spill dictionary](https://github.com/eliottcassidy2000/math/commit/12281627c5a5ee2d37bf919ba081f9a59b55422b), the second spill can share an ending with landings 4, 5 and 3k−2 in two seven-bit classes, y≡11 or 75 modulo 128. Neither color is eliminated by the formal reverse-word height comparison. The exact asymptotic height costs at rung k differ by two or three inverses. At k=7 the costs are **14 versus 17**. In fact the bounds can both be reached by words passing all four dyadic guards, on appropriate marked seed classes, without requiring ternary legality for the proposed new source.

Fix k≥7, B=8^k m and Z=9^k m. The start at 3k−2 is (4/3)Z−7; it has strictly larger slope in B than the second spill and the two early landings. A common full inverse word with length l and h odd moves has positive slope 2^l/3^h as a function of its landing. Its largest output slope relative to B is therefore (4/3)(9/8)^k 2^l/3^h. At fixed k, a positive output is eventually below B−5 precisely when this slope is strictly below one, provided there is no slope equality. Equality would require both l=3k−2 and h=2k−1; for the maximizing words below it would require k=5 or k=6, outside the range. For words with fewer odds at any shorter cutoff, monotonicity excludes a hidden improvement.

The last seven moves are 1001011 and 0001011 respectively, with four and three ones. The fresh first move must be even, separate from this ending whenever l≥8. Thus the maximum h is l−4 and l−5 respectively. A length-seven word cannot improve either bound: the first color starts odd, and the second has slope greater than one even at k=7. Put a=4 or 5 for the two colors. The sharp slope threshold is the least integer l satisfying
$$
 4\cdot 9^k\cdot2^l\cdot3^a < 3\cdot8^k\cdot3^l.
$$
The two real thresholds differ by log(3)/log(3/2), strictly between 2 and 3. Taking the least integers gives either difference, exhibited at k=7 (14,17) and k=9 (15,17).

These same maximal odd counts can be attained while passing the four full dyadic guards:
- Choose Z≡105 mod 8192 and y≡907 mod 2048. The last eleven moves decode to 11111001011 with eight odds. The second-spill read is 932=4·233 modulo 2048, so it is a 2-adic square, and the earlier three reads pass by the seven-bit dictionary.
- Choose Z≡281 mod 8192 and y≡1739 mod 2048. The last eleven moves decode to 11110001011 with seven odds. The second-spill read is 1808=16·113 modulo 2048, again a 2-adic square, and the earlier three reads pass.

In each case prepend an even move and fill every other preceding position with an odd move. The minimal lengths above are at least 14, so this keeps the first move fresh and attains exactly l−a odds. The last eleven moves determine all the displayed dyadic bits independently of the earlier prefix. For each fixed k the requisite Z classes give m≡1 mod 8; by the [genuine-seed isometry](https://github.com/eliottcassidy2000/math/commit/dd221b71e1a1636e5723a316c6a7e9364279335e) and the [spill address realization](https://github.com/eliottcassidy2000/math/commit/12281627c5a5ee2d37bf919ba081f9a59b55422b), there are arbitrarily large representatives in the original marked family. Thus height and dyadic testing together do not eliminate either refined ending in this carrier. These are **formal extra inverse words**, not new integer square joins: they are not required to pass the odd-inverse congruences or linked odd-prime tests.

~~~js
function word(y,n){let w="";for(let j=n;j>0;j--){const b=y&1;w=b+w;y=((b?3*y+1:y)>>1)&((1<<(j-1))-1);}return w;}
function L(k,a){let l=7n;for(;4n*9n**k*2n**l*3n**a>=3n*8n**k*3n**l;l++);return l;}
for(const [Z,y,w] of [[105,907,"11111001011"],[281,1739,"11110001011"]]){
 if(word(y,11)!==w || (y&127)!==((23-4*43*Z)&127))throw Error("address");
 let a=(y+(Z-5)/4)&2047,v=0;while(a%2===0){v++;a/=2;}
 if(v%2||a%8!==1||v>8)throw Error("square");
}
if([L(7n,4n),L(7n,5n),L(9n,4n),L(9n,5n)].join()!=="14,17,15,17")throw Error("height");
~~~

## Why a common full word cannot be promoted unchanged

At the two early landings the difference of the starting values is Y_5−Y_4=27B/32−3, of exact 3-adic valuation one. While both paths use the same inverse prefix with a moves and b odd moves, their difference is 2^a(Y_5−Y_4)/3^b. Thus two common odd inverses already make simultaneous integer legality impossible. A genuine shared *terminal suffix* with several odd moves must have preceding branches that separate before a second common odd inverse. The formal common words above make the height comparison simple, but actual candidates cannot use those full words at both early landings.
