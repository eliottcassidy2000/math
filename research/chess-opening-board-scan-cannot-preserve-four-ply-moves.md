# Four plies already prevent any board-only legal-move quotient

The [20-opening test](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md) separates all two-ply positions with the 39-dimensional line scan. There is nevertheless an information loss no improvement to the scan or binary board can repair: **the entire piece placement and next player can agree, yet next legal moves disagree**.

Consider these legal UCI histories from the starting position:
```
A: e2e4 g8f6 e4e5 d7d5
B: e2e4 d7d5 e4e5 g8f6
```
The positions have the same piece placement, White to move, and all castling rights. A has the en-passant square d6; B does not. White's e5d6 en passant is legal in A (it does not expose White's king), but unavailable in B. In fact A has 32 legal White moves and B has 31. Thus the mismatch persists even if a proposed move quotient ignores move labels but must preserve the number of options. A fortiori the rank-39 scan and even the entire 64-square placement fail to determine that count.

This is the **first possible horizon for a piece-placement alias with differing en-passant options** from the usual start: a white pawn cannot reach rank five before its second move, nor a black pawn rank four before its second move. At histories of length ≤3, the player about to move has made at most one move, and that move cannot put a pawn on the required rank. This minimality claim is only about en passant, not about aliases of a coarser scan. A binary history mark separates the displayed states, while no reweighting of the same static cells can. It does not follow that a quotient retaining this mark is Nim, and it does not resolve the value or mutual-fortress question.

## Replay

Use the starting position, `ap`, `legal`, and `pseudo` routines in the linked opening test. Those routines omit en passant. The extra move is verified here by the only additional check needed beyond the stated double push and pawn placement: after making the en-passant capture, White's king is not attacked.
```js
const A=["e2e4","g8f6","e4e5","d7d5"], B=["e2e4","d7d5","e4e5","g8f6"];
function walk(word){
 let board=base,white=true;
 for(const label of word){
  const m=legal(board,white).find(j=>lab(j)===label);
  if(!m)throw Error(label);
  board=ap(board,m);white=!white;
 }
 return board;
}
const a=walk(A),b=walk(B);
if(a.join()!==b.join())throw Error("piece placement");
if(a[36]!=="P"||a[35]!=="p"||a[43]!==".")throw Error("en passant geometry");
const c=a.slice();
c[36]="."; c[35]="."; c[43]="P";
if(pseudo(c,false,true).some(([,i])=>c[i]==="K"))throw Error("self check");
if(legal(a,true).length!==31||legal(b,true).length!==31)throw Error("ordinary moves");
```
Standard en-passant immediacy is [FIDE Article 3.7.3](https://handbook.fide.com/chapter/E012023). No castling or promotion can occur in the displayed positions on the next move; the initial home squares still rule both out.
