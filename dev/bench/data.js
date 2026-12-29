window.BENCHMARK_DATA = {
  "lastUpdate": 1798549223718,
  "repoUrl": "https://github.com/gg-codebot/rabe",
  "entries": {
    "Benchmark": [
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "5284653cc7cdc1ca47d3d0fb745b613a7d3c6fb9",
          "message": "feat: electric_rabe writes upper limits of the precession frequency (#160)\n\n* feat: electric_rabe writes upper limits of the precession frequency\n\nOmega_hat d(g_off)/d(xi_0) is neglected against g_off during one bounce. With\nthe rms mode number of g_off over the field line label,\nm_rms = sqrt(sum m^2 P_m/sum P_m) = ||dg_off/dxi_0||/||g_off||, and the bounce\ntime tau_b v next to the trapped-passing boundary from the bounce integrals, the\nlabel drifts by less than 1/m_rms per bounce for Omega_hat < 1/(tau_b v m_rms),\nconverted to the poloidal convention of the input by |M iota - N|/nfp.\n\nNew outputs: g_off_m_rms and Omega_hat_limits per collisionality,\nOmega_hat_lowest_limit (valid for all collisionalities of the file).\nget_boundary_bounce_length is shared with get_max_valid_l_c.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* feat: electric_rabe writes the g_off modes without precession\n\ng_off_modes(collisionality, label_mode): sine coefficients of g_off over the\nfield line label, so that g_off_m_rms and the precession limits can be checked\nfrom the output.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* electric_rabe: precession limit within the line limit\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* get_boundary_bounce_time and get_max_valid_Omega_hat\n\nNamed like bounce_time_weighted and get_max_valid_l_c.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* golden: electric_rabe record with the precession limits from a clean build of 0b28775\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* test_rms_mode_number uses not_same\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* test_rms_mode_number: only the single mode cases\n\nThe two-mode case restated the formula.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n* update: notatoin\n\n* fix: get_boundary_bounce_time typo, line length\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n\n---------\n\nCo-authored-by: bot <bot@tugraz.at>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>\nCo-authored-by: Bot <bot@tug-swl-228-140.tugraz.at>\nCo-authored-by: GeorgGrassler <georg.grassler@tugraz.at>",
          "timestamp": "2026-11-29T17:40:45Z",
          "tree_id": "fbd5697d6e87cca3d40eef1db78f6913a1a9913a",
          "url": "https://github.com/gg-codebot/rabe/commit/5284653cc7cdc1ca47d3d0fb745b613a7d3c6fb9"
        },
        "date": 1795974934068,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 1.0016,
            "unit": "ratio",
            "extra": "current: 25460 ms, baseline: 25420 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 25460,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "albert@tugraz.at",
            "name": "Christopher Albert",
            "username": "krystophny"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": true,
          "id": "062dc9dd5c079f57daf171864019daaea7b41bdd",
          "message": "Pin libneo to af9da0d and fix the tests and flang build (#165)\n\n* Initialise xi_0 in the fieldline test and print restart errors as one record\n\ntest_integration_along_fieldline read the uninitialised xi_0 of its field\nline; with libneo 9f7e77f the CI runner found 999 maxima at 6.5e160 instead\nof 2. The restart mismatch message was list-directed, which flang wraps\nbefore the text TestSavedBounceIntegralsMismatch looks for.\n\n* Link myplot_lib where test_find_turning_points uses it\n\nflang resolves module files only through the targets a test links;\ngfortran found myplot_module.mod by accident.\n\n* Pin libneo to af9da0d with the legacy Boozer construction and build with flang",
          "timestamp": "2026-12-16T18:20:32Z",
          "tree_id": "11178bde5cd720dfb10a5ada03414ca74cf1924a",
          "url": "https://github.com/gg-codebot/rabe/commit/062dc9dd5c079f57daf171864019daaea7b41bdd"
        },
        "date": 1798481207526,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9908,
            "unit": "ratio",
            "extra": "current: 31170 ms, baseline: 31460 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31170,
            "unit": "ms"
          }
        ]
      },
      {
        "commit": {
          "author": {
            "email": "georg.grassler+bot@student.tugraz.at",
            "name": "gg-codebot",
            "username": "gg-codebot"
          },
          "committer": {
            "email": "noreply@github.com",
            "name": "GitHub",
            "username": "web-flow"
          },
          "distinct": false,
          "id": "9b2cd2bd397595d57da89a5b3493678a167a5de4",
          "message": "ci: one issue while the scheduled wheel build fails (#167)\n\nOpened on the first failed (or cancelled) scheduled or release run and\nassigned, commented on by later failures, closed by the next green run.\nCancelled jobs count, as a macOS job that no runner picks up ends as\ncancelled, which is how the build went unnoticed since November.\n\nCo-authored-by: Bot <bot@Testers-MacBook-Pro.local>\nCo-authored-by: Claude Opus 5.5 <noreply@anthropic.com>",
          "timestamp": "2026-12-28T21:13:25Z",
          "tree_id": "8c465b9cd451cbea77bc8ee25ece86332cac615a",
          "url": "https://github.com/gg-codebot/rabe/commit/9b2cd2bd397595d57da89a5b3493678a167a5de4"
        },
        "date": 1798549222979,
        "tool": "customSmallerIsBetter",
        "benches": [
          {
            "name": "execution time ratio (current/baseline)",
            "value": 0.9829,
            "unit": "ratio",
            "extra": "current: 31560 ms, baseline: 32110 ms"
          },
          {
            "name": "execution time (current, Release)",
            "value": 31560,
            "unit": "ms"
          }
        ]
      }
    ]
  }
}