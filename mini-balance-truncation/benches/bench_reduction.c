#include "balance_truncation.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Performance benchmark for balanced truncation */
int main(void) {
    printf("=== Balanced Truncation Benchmark ===\n\n");
    srand(42);

    int test_sizes[] = {5, 10, 20, 50, 100};
    int n_tests = sizeof(test_sizes) / sizeof(test_sizes[0]);

    printf("%-8s %-16s %-16s %-16s\n", "n", "Time (ms)", "HSV time", "BT time");
    printf("%-8s %-16s %-16s %-16s\n", "---", "--------", "--------", "------");

    for (int t = 0; t < n_tests; t++) {
        int n = test_sizes[t];
        LTISystem* sys = bt_random_stable_system(n, 1, 1);

        clock_t start = clock();
        HankelSVD* hsv = hankel_svd_from_system(sys);
        clock_t hsv_time = clock();

        int r = n / 2;
        if (r < 1) r = 1;
        BTOptions opts = bt_options_default();
        opts.r = r;
        BalancedTruncation* bt = balanced_truncation(sys, &opts);
        clock_t bt_time = clock();

        double t_hsv = (double)(hsv_time - start) * 1000.0 / CLOCKS_PER_SEC;
        double t_bt = (double)(bt_time - hsv_time) * 1000.0 / CLOCKS_PER_SEC;
        double t_total = (double)(bt_time - start) * 1000.0 / CLOCKS_PER_SEC;

        printf("%-8d %-16.3f %-16.3f %-16.3f\n", n, t_total, t_hsv, t_bt);

        hankel_svd_free(hsv);
        bt_result_free(bt);
        lti_free(sys);
    }

    printf("\nBenchmark complete.\n");
    return 0;
}
