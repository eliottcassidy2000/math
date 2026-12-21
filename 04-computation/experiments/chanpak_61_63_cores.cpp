// Filter upper-triangle tournaments for the small source cores.
// Build and supply inputs through chanpak_61_63_transition.py.
#include <iostream>
#include <string>

static int height(const int *out, int n) {
    int dp[512][9];
    const int full = (1 << n)-1;
    for (int mask = 1; mask <= full; ++mask) {
        int total = 0;
        for (int vs = mask; vs; vs &= vs-1) {
            int v = __builtin_ctz(vs), rest = mask ^ (1 << v);
            int count = (rest == 0);
            for (int ws = rest & out[v]; ws; ws &= ws-1)
                count += dp[rest][__builtin_ctz(ws)];
            dp[mask][v] = count;
            total += count;
        }
        // Every path on an induced subset extends by ordered insertion.
        if (total > 113 || mask == full) return total;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    int n = std::stoi(argv[1]);
    if (n < 5 || n > 9) return 1;
    std::string word;
    while (std::cin >> word) {
        if (int(word.size()) != n*(n-1)/2 || word.find_first_not_of("01") != std::string::npos)
            return 1;
        int out[9] = {}, t = 0;
        for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) {
            if (word[t++] == '1') out[i] |= 1 << j;
            else out[j] |= 1 << i;
        }
        int h = height(out, n);
        if (h == 61 || h == 63 || h == 113) {
            std::cout << h;
            for (int i = 0; i < n; i++) std::cout << " " << out[i];
            std::cout << "\n";
        }
    }
}
