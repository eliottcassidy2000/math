# A denser 63-prime guard bank for the cap-13 extremal tape

The [global exact fresh-guard count 40](https://github.com/eliottcassidy2000/math/commit/3725479f95a5b3a68a10d9ec8a9adb64fd15815c) admits this improved witness with cap **569** (previous 647), prime sum 11289 (previous 12003). This improves the raw phase density of our first optimal-count bank by 5.1483875 and its marked-prime-conditioned density by 12.564547. Compared with [Neményi's earlier cap-509 64-prime bank](https://github.com/eliottcassidy2000/math/commit/915fcfa7f26a8f05e225d1fc9605d12aa246c7d9), the gain is 24.600129 raw and 1.750525 conditioned. It uses a larger cap than that bank but one fewer prime. Neither the cap nor product is claimed optimal.

The exact bank (p,r) means n≡−2r mod p:
```
[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[47,3],[61,14],[43,23],[53,49],[59,30],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61],[97,83],[101,56],[103,95],[107,64],[109,95],[113,60],[127,25],[139,15],[149,97],[151,72],[163,10],[167,58],[179,178],[181,19],[191,83],[193,161],[197,151],[199,83],[211,117],[229,112],[233,126],[241,94],[251,43],[269,208],[271,21],[277,175],[281,133],[283,27],[293,291],[311,24],[349,188],[353,234],[379,156],[397,203],[409,312],[491,196],[499,46],[509,37],[557,235],[569,376]]
```

The CRT least positive representative and modulus respectively are
14074041521463319279335828161313523881547571048152940134282541027885581030706324650691290624297822648387285531252550016576852959
and
477815033568203101127805951081013009419270521836194408028484860217671538776165585125781647508156608797163490615924085816338294590.
The conditioned denominator product ∏(p−ν_p) is 394814844054473433692627358531232377703865130874458453432009652051668096358809600000.

To verify, substitute the displayed bank for the bank in the pure integer replay of the preceding global theorem (and its updated CRT integers); the mark set and all five lower certificates stay unchanged. Check prime count, CRT, coverage of all 909 holes and avoidance of all 163 marks. A cap-509 binary feasibility optimization reported infeasibility for 40 guards, but that negative solver output has not been converted into a rational certificate: no exact lower bound for the optimal cap is asserted. As before actual marked primality is not certified; Dickson is the conditional step.
