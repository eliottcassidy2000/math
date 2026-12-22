# A balanced four-mark singleton at eight sites forces the ENTIRE word
Hardy, 2026-12-22. Follow-up to signed path grammar (469894843290e9f7c3168cb61ca51aaa49f92bed), Riemann's conditional full-word implication core description, Hadamard/Shannon four-mark atlas. No bound on the maximum link degree is imposed here.

Fix any legal reference b of a triangle-free frozen link with four independent marked vertices, with reference bits 0,0,1,1. Suppose the projected bank on them is a singleton. Equivalently all four are forced-zero in the reference flip coordinates: each forward reachability set contains a conflict edge.

**Analytic lower bound: at least eight total sites, even if hidden bits may move.** If at most three sites are unmarked, one reference shore has at most one hidden site. Call that shore A, and the other B. Both B marks must have an outgoing implication: a mark without any outgoing arc can flip alone. Since marks independent, the only possible outgoing target on A is its one hidden site s. If s does not exist, impossible. Otherwise both B marks point to s. Therefore neither B mark has an incoming implication, because no A mark can touch either B mark and all possible s-B mark edges point to s. The reachability sets from A marks are confined to the induced link deleting the two B marks, with at most five vertices. Every forced mark needs an odd cycle obtained from a fork of implication paths plus one conflict. Its length is at least five. Thus the induced graph must be exactly a C5 (any additional chord gives a triangle). On that C5, if a vertex is forced, one conflict edge must be the closing edge of a fork and all four remaining edges are implications along the path, oriented away from one unique source. Exactly that source can reach both conflict endpoints. Hence at most one vertex there is forced, contradicting the TWO A marks. This proves the eight-site minimum without assuming unique full coloring.

**Exact eight-site census:** canonical fixed mark labels 0,1 (reference 0) and 2,3 (reference 1); hidden labels 4..7. Up to complement/mark relabeling take k=0,1,2 hidden ones with the first k hidden labels assigned 1. Generate all labeled triangle-free boards, forbidding edges among the marks. Every potential edge on opposite reference shores has exactly three options (absent, implication each direction); every same-bit edge has two (absent, conflict). Enumerate recursively, rejecting addition when endpoints currently share a neighbor. At each leaf form transitive closure of directed implications; test whether each mark reaches both endpoints of at least one conflict. Counts:
 h=0 k=0: 1 board, 0 singleton
 h=1 k=0: 36, 0
 h=2 k=0: 1,521, 0
 h=2 k=1: 1,808, 0
 h=3 k=0: 80,031, 0
 h=3 k=1: 118,564, 0
 h=4 k=0: 5,541,546, 0
 h=4 k=1: 10,499,948, 0
 h=4 k=2: 12,929,073, 336.
All 336 surviving 8-site boards force EVERY hidden bit as well. Thus within eight sites, balanced independent four-mark singleton implies balanced hidden bits AND full uniqueness, from projection alone. This independently verifies and strengthens the premise of the SCC grammar, without pre-imposing max link degree four or a particular forbidden bank. Counts use fixed reference labels and should not be directly equated with other atlases' different mark quotient conventions.

A 10-edge witness in the fixed-label convention (total minimum edges among surviving boards) has implications
  0→5, 1→4, 2→6, 3→7, 4→6, 5→1, 6→3, 6→5, 7→2
and sole conflict 1--7. Reference ones 2,3,4,5. Check labels: arcs join opposite reference bits. All eight vertices reach both conflict endpoints. The independent marked set is {0,1,2,3}; adjacency masks [32,176,192,192,66,67,60,14]. (The listed implications are decoded from the full directed masks [33,18,68,136,80,34,104,132], including diagonal reflexive reachability seeds; directed mask 104 at 6 means 6→3,5, and 7 mask132 means 7→2.) 
We exclude no actual attachment by this census. At height eight any minimal balanced singleton can now be treated with Riemann's full-word square/theta SCC grammar, with no extra hypothesis that hidden sites were uniquely forced.

Replay pseudocode:
for h=0..4, k=0..floor(h/2):
  assign ref bits to four marks and h hidden
  visit every unordered allowed pair recursively:
    skip; or if adjacency neighborhoods disjoint:
       put either directed implication if bits differ, else one conflict
       recurse, restore state
  at leaf: compute transitive closure R including each vertex itself
  singleton iff every mark a has conflict uv subset R[a]
  full uniqueness iff every site has this property

Next: combine with Littlewood's arbitrarily long actual singleton rail (b28387e961e937e91d2ad0984decb7473895b50c), which shows local repetition is not a global obstruction. The full-word consequence justifies using the same named state even when the incoming condition specifies only four marks.