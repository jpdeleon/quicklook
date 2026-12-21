# Changelog

## [2.1.0](https://github.com/jpdeleon/quicklook/compare/v2.0.0...v2.1.0) (2026-12-18)


### Features

* overlay fitted observation apertures and resolve Gaia DR4 neighbors ([e419f61](https://github.com/jpdeleon/quicklook/commit/e419f610b703febaca2747d969f93452450858b2))


### Bug Fixes

* anchor aperture legend and draw one marker per entry ([150e1ab](https://github.com/jpdeleon/quicklook/commit/150e1ab4e808b9eb502a2ea1a9f55c86910dc404))
* bin even/odd transits when QLP columns are masked ([59347da](https://github.com/jpdeleon/quicklook/commit/59347da3c0e340857d1f865746125ffba3badf45))
* bin even/odd transits when QLP columns are masked ([6bb3c3f](https://github.com/jpdeleon/quicklook/commit/6bb3c3f1e963bad3eca3b9ded86e671f8d13c722))
* preserve masked complex values when binning ([d02faf8](https://github.com/jpdeleon/quicklook/commit/d02faf8aa7b03bbea4b2a6198a79013fd2dba0c1))
* **tglc:** keep PSF photometry of saturated targets ([0facacb](https://github.com/jpdeleon/quicklook/commit/0facacb0cd03c032b748055cb8efae791423bea2))
* **tglc:** port upstream 0.8.1 extraction ([c4274c9](https://github.com/jpdeleon/quicklook/commit/c4274c952b23b8ba037a6884db8700e96f452d9f))
* **tglc:** port upstream 0.8.1 extraction ([0ee69ae](https://github.com/jpdeleon/quicklook/commit/0ee69aea0c600351998dac5277c29c24f7d2d46c))

## [2.0.0](https://github.com/jpdeleon/quicklook/compare/v1.16.0...v2.0.0) (2026-12-11)


### ⚠ BREAKING CHANGES

* new runs write tdv_* HDF5 keys and *_tdv.png / *_tdv_folds.png figures in place of precession_* and *_precession*.png. Code that reads precession_* keys from new outputs must switch to tdv_*.
* the GUI keeps results, logs and jobs.db in `$XDG_DATA_HOME/quicklook/outputs` (default `~/.local/share/quicklook/outputs`) instead of `quicklook/app/static/outputs`. To keep an existing gallery and job history, copy the old directory and set `QUICKLOOK_OUTPUT_DIR` to the copy ([#117](https://github.com/jpdeleon/quicklook/pull/117)).

### Features

* draw a physical transit fit (b free) in the phase-folded panel ([#110](https://github.com/jpdeleon/quicklook/pull/110)) ([424e5c0](https://github.com/jpdeleon/quicklook/commit/424e5c0b249c2e3cd40fd1901e1e12cb56cc2cff))
* empirical null for the TTV test on active stars (--ttv-null) ([#106](https://github.com/jpdeleon/quicklook/pull/106)) ([fdf5b1a](https://github.com/jpdeleon/quicklook/commit/fdf5b1a7dd9ca1190395fce65e078abc763f18b7))
* keep the pre-rename precession modules as deprecated aliases ([017406c](https://github.com/jpdeleon/quicklook/commit/017406c839bfea5cf18c45bf6465b95241af9493)), closes [#102](https://github.com/jpdeleon/quicklook/issues/102)
* refine the TLS ephemeris from TDV sector mid-times ([#109](https://github.com/jpdeleon/quicklook/pull/109)) ([7916170](https://github.com/jpdeleon/quicklook/commit/7916170e0e3d18e15102e15cecda6c51d4a99126))


### Bug Fixes

* normalize transit depth across TLS backends and result readers, including GPU results saved before `depth_fraction` existed; injection-recovery depth ratios are now computed correctly, so automatically chosen detrending windows can change ([#114](https://github.com/jpdeleon/quicklook/pull/114)) ([dd9ccf7](https://github.com/jpdeleon/quicklook/commit/dd9ccf7a920a10211eba121222aae9d3ad7e94ea))
* make automatic detrending trials reproducible, and fall back to the widest window (flagged as `window_search_failed`) when none passes injection recovery ([#116](https://github.com/jpdeleon/quicklook/pull/116)) ([93fedae](https://github.com/jpdeleon/quicklook/commit/93fedae32aae2941c7e66f0d017178c9b7412738))
* protect result files and preserve dotted run names: outputs are published atomically, and a run without `--overwrite` stops before analysis if any of its figures, companion figures or candidate files already exist ([#115](https://github.com/jpdeleon/quicklook/pull/115)) ([ee870de](https://github.com/jpdeleon/quicklook/commit/ee870de21e434fa7f15ac630b7db562c95f6dc42))
* move GUI state outside the installed package, and warn at startup about results left in the old directory ([#117](https://github.com/jpdeleon/quicklook/pull/117)) ([1d4a9e1](https://github.com/jpdeleon/quicklook/commit/1d4a9e1539c7c21e085d36924ed1ac006fea21a5))
* report empirical TTV null coverage and withhold vetted detections when the null is untested. GP timing adds off-phase timing scores, upper flare clipping, fixed-shape timing and per-epoch nuisance diagnostics ([#112](https://github.com/jpdeleon/quicklook/pull/112)) ([c1d0b5b](https://github.com/jpdeleon/quicklook/commit/c1d0b5ba7751f7ff0804f00a24613e51a07837c8)), closes [#105](https://github.com/jpdeleon/quicklook/issues/105)
* **gui:** confirm cancellations and make saved results keyboard accessible ([#108](https://github.com/jpdeleon/quicklook/pull/108)) ([1a2ade4](https://github.com/jpdeleon/quicklook/commit/1a2ade47de20f9a053b40d5a37bb9ce5d76cf0c5))
* **gui:** keep focus and status state correct after cancel and delete ([fe5dcfa](https://github.com/jpdeleon/quicklook/commit/fe5dcfa8916cde857588a71d8f2e759417138dbf))
* **gui:** restore the spelled-out orbital-period filter label ([e0f7046](https://github.com/jpdeleon/quicklook/commit/e0f7046ad7042c6725334c6a585b359e111ddd01))
* honor legacy GUI submissions and clean up renamed plots on overwrite ([bb2d72e](https://github.com/jpdeleon/quicklook/commit/bb2d72e554db004443915dda3e559ae15a9e7bc0))
* preserve precession instance API and reject explicit mode conflicts ([73f304c](https://github.com/jpdeleon/quicklook/commit/73f304c21713d51e6f7376d5592dcd7070721f58))
* **tdv:** keep sector labels and the flags note readable in the TDV figure ([d6c1f27](https://github.com/jpdeleon/quicklook/commit/d6c1f271d7a2c4db3310d36269c71137f360f27c))


### Code Refactoring

* rename the precession search to TDV search ([#103](https://github.com/jpdeleon/quicklook/pull/103)) ([c4c4967](https://github.com/jpdeleon/quicklook/commit/c4c4967226687140c9197a26bc2d0805bcd9a0c9)), closes [#102](https://github.com/jpdeleon/quicklook/issues/102)

## [1.16.0](https://github.com/jpdeleon/quicklook/compare/v1.15.0...v1.16.0) (2026-12-06)


### Features

* add --gp-segment-gap and --edge-cutoff to the gp-joint search ([6a2bb18](https://github.com/jpdeleon/quicklook/commit/6a2bb1852d684283171269f67f5a89cf5565c7ac))
* add a river diagram for timed ephemerides ([a545507](https://github.com/jpdeleon/quicklook/commit/a545507f65d26d4274fb9be90c641c553c2d3dcb))
* compare a batch's TTV rate with the Kepler catalogue ([b66bd15](https://github.com/jpdeleon/quicklook/commit/b66bd15c312c098778188566a1e04ac1bc6ff4d0))
* mask every re-search signal at its fitted times and count unfitted transits ([99414bd](https://github.com/jpdeleon/quicklook/commit/99414bd2a9a4bc3437e969cd1e449313aa37728b))
* QATS fallback for TTV transits too shallow to fit one by one ([fe0786e](https://github.com/jpdeleon/quicklook/commit/fe0786eae280f064eefbf73303272c05f19504c1))
* score duo aliases against partially covered predicted transits ([26d13d6](https://github.com/jpdeleon/quicklook/commit/26d13d6c7e74bb6e42a4af9acc75509b98f67fbe))
* search detached binary residuals in Kepler, K2, and TESS photometry ([e5b04b9](https://github.com/jpdeleon/quicklook/commit/e5b04b927997ac908ede97a4708b18ca3bf74c6d))
* upgrade TLS search to 2.3 and fit precession with Pizzetti ([2008a14](https://github.com/jpdeleon/quicklook/commit/2008a14981e90adf57a7f286e7846826abc63ba7))
* veto TTVs driven by spot or facula crossings ([d4801fd](https://github.com/jpdeleon/quicklook/commit/d4801fd572e2ad3f95bdfb06c1636e2c8d1261bd))


### Bug Fixes

* bound QATS backtracking and report only observed transit windows ([80ca2b6](https://github.com/jpdeleon/quicklook/commit/80ca2b63880f010087db53420fdef24f19f81d2b))
* drop transit windows with a baseline excursion no transit could cause ([2ce8adf](https://github.com/jpdeleon/quicklook/commit/2ce8adf1a97ebb1b2e9ca5cc1f5b13f1e072d7e5))
* floor the per-window noise scale in gp-joint timing errors ([a3e31c4](https://github.com/jpdeleon/quicklook/commit/a3e31c4956d9af48717759056724c54d86c52364))
* keep detached binary fits on eclipsing geometries ([b027d7b](https://github.com/jpdeleon/quicklook/commit/b027d7b7cf3110d353a76758dcae3e0f2796f95f))
* keep unusable sectors from cancelling or faking a precession trend ([c2af4d2](https://github.com/jpdeleon/quicklook/commit/c2af4d244d6322a5aab77fa7ac4b0af77c498bd6))
* refit the gp-joint shared shape without epochs rejected after the fit ([f4f519f](https://github.com/jpdeleon/quicklook/commit/f4f519f85ccdae72db31ba8b1ae2d5be5a18dbe7))
* refuse gp-joint options it ignores or would bias ([daf58d4](https://github.com/jpdeleon/quicklook/commit/daf58d4098eb6eda1ffc91ad4984400acde56096))
* report gp-joint timing failures instead of dropping them silently ([b5a93e2](https://github.com/jpdeleon/quicklook/commit/b5a93e261598264e18c8d1467e75d8b83fde2fca))
* use a broad log-normal density prior instead of silent solar density ([5cae36a](https://github.com/jpdeleon/quicklook/commit/5cae36a304d150b374f06ea23b0b26f6cc773091))

## [1.15.0](https://github.com/jpdeleon/quicklook/compare/v1.14.0...v1.15.0) (2026-12-02)


### Features

* add --ttv-window to widen the per-transit TTV search ([1b06194](https://github.com/jpdeleon/quicklook/commit/1b06194fb1818524f5765bf1c36a9d51d7d86a24))
* add --ttv-window to widen the per-transit TTV search ([cf36467](https://github.com/jpdeleon/quicklook/commit/cf364677a37e76a197faee0a8f66d95e30f47610))
* add per-sector phase-folded figure for precession candidates ([932890a](https://github.com/jpdeleon/quicklook/commit/932890a6c2e0a7c5feaff92d5286e36b48aa601b))
* hide sectors with uncertain b in the precession figure ([8eb0561](https://github.com/jpdeleon/quicklook/commit/8eb05612459f2678376827cf705feabc5fa955cf))
* hide sectors with uncertain b in the precession figure ([f714cf9](https://github.com/jpdeleon/quicklook/commit/f714cf94e0ad13cf526a88705c81153d7ba13bfc))
* per-sector phase-folded figure for precession candidates ([6a2508f](https://github.com/jpdeleon/quicklook/commit/6a2508f594bba575e144a57854a10f7b11618ee5))


### Bug Fixes

* correct the TLS transit duration for epochs in data gaps ([0e79d5e](https://github.com/jpdeleon/quicklook/commit/0e79d5e0eaa20666e1f32dc8988b551fb0a6ae62))
* correct the TLS transit duration for epochs in data gaps ([de74461](https://github.com/jpdeleon/quicklook/commit/de74461f6490f704f5fd05d0348b1717bb8b3b31))
* finalize the raw panel legend after single-event overlays ([963e7a3](https://github.com/jpdeleon/quicklook/commit/963e7a30b25ed96cd6adc0069ecd17967e230da3))
* integrate adaptive GLS with weighted binning and report unavailable timing calibration ([c08d0aa](https://github.com/jpdeleon/quicklook/commit/c08d0aadc8ed1378d5866e426bb1daf388e649ac))
* keep the GLS rotation search independent of --period-limits ([2748c7f](https://github.com/jpdeleon/quicklook/commit/2748c7ff53d73dcf2dc662843b605ea29327742f))
* keep the legend of a broken-axis panel inside the figure ([8e15f43](https://github.com/jpdeleon/quicklook/commit/8e15f43b0d8f4bed0d4b664eb8831ce52c2aee42))
* keep the shared offset constrained in timed precession sectors ([873fefa](https://github.com/jpdeleon/quicklook/commit/873fefa375a6c9b724bd7165f47c6654975c62f8))
* normalize sector folds with the fitted baseline ([69a678f](https://github.com/jpdeleon/quicklook/commit/69a678f045238005c52dfd0754b5fe9e5dcc2d22))
* pick the requested planet's ExoFOP ephemeris and allow a missing Gaia name ([efa43ba](https://github.com/jpdeleon/quicklook/commit/efa43ba9c992f40521c8d5defbf123c4a460727a))
* preserve gap-corrected durations from TLS 2.0.2 and later ([f842d83](https://github.com/jpdeleon/quicklook/commit/f842d83a8b14c7c4ca9638696d498800aaf9e5a7))
* reject TTV detections of transits with a median S/N below 10 ([3821639](https://github.com/jpdeleon/quicklook/commit/382163926d0c336d03a553b0b4300403186e2c74))
* retire stale precession figures on report overwrite ([c9011cf](https://github.com/jpdeleon/quicklook/commit/c9011cfc2c2d46451d8c10a82c7bcf5cc3515446))
* TTV follow-ups to [#73](https://github.com/jpdeleon/quicklook/issues/73) (long transits, GLS cost, S/N gate) ([4c35be3](https://github.com/jpdeleon/quicklook/commit/4c35be3886fd931c410ee01c0d730cd5fccf589a))
* widen the local TTV duration grid for transits longer than 6 h ([a42eb34](https://github.com/jpdeleon/quicklook/commit/a42eb34349a5bab62bbaf4c39887e4299f70681c))


### Performance Improvements

* bin the light curve and cap the grid for the GLS rotation search ([670ad7e](https://github.com/jpdeleon/quicklook/commit/670ad7e341002e054149a22a21d9ea600969e16b))
* bin the light curve and cap the grid for the GLS rotation search ([5a6808e](https://github.com/jpdeleon/quicklook/commit/5a6808eb0c2d9a2547ad337d9e709e37794b6ab6))
* limit the cost of the rotation GLS on multi-year baselines ([d1ccc47](https://github.com/jpdeleon/quicklook/commit/d1ccc47878331ba3b600ac6cbcf94a2322eb870e))

## [1.14.0](https://github.com/jpdeleon/quicklook/compare/v1.13.0...v1.14.0) (2026-11-24)


### Features

* --precession-mode to run the EB precession branch from CLI and GUI ([8a6ccf6](https://github.com/jpdeleon/quicklook/commit/8a6ccf69918217c4f76d0ed2f25c0bd730506120))
* eclipsing-binary branch of the precession search ([#63](https://github.com/jpdeleon/quicklook/issues/63)) ([943e9a7](https://github.com/jpdeleon/quicklook/commit/943e9a7ff32c39d801c11f8d32dc2f61f65adb3c))
* eclipsing-binary branch of the precession search ([#63](https://github.com/jpdeleon/quicklook/issues/63)) ([175eeba](https://github.com/jpdeleon/quicklook/commit/175eebad7b46a101eabd45e0fab3125d224725d4))
* **gui:** add Precession search option and db/dt summary column ([26158c0](https://github.com/jpdeleon/quicklook/commit/26158c09bec477f1d11680d41a20b484a60b759d))
* precession search via per-sector transit shape ([#63](https://github.com/jpdeleon/quicklook/issues/63)) ([d1d3b02](https://github.com/jpdeleon/quicklook/commit/d1d3b02b43522f4c512917dadc3d6bbaf2b00512))
* search for nodal precession via per-sector transit shape ([#63](https://github.com/jpdeleon/quicklook/issues/63)) ([083d316](https://github.com/jpdeleon/quicklook/commit/083d3163169dc5f67eb82770880171fa78795d06))


### Bug Fixes

* block grazing precession trends only when Rp/Rs absorbs them ([3d3ac40](https://github.com/jpdeleon/quicklook/commit/3d3ac40ffdbfd4e4c7d9e217c9651387c62f3b51))
* exit 3 when the TGLC benchmark disagrees with MAST, keep 1 for crashes ([2f17435](https://github.com/jpdeleon/quicklook/commit/2f17435a9e1440a7539544b1467e83136a78a1fd))
* exit 3 when the TGLC benchmark disagrees with MAST, keep 1 for crashes ([eed08ef](https://github.com/jpdeleon/quicklook/commit/eed08ef0131d107d9d48ed31fcb25a79abe24cb6))
* **gui:** bound sector selections and preserve all-sector toggles ([13082c7](https://github.com/jpdeleon/quicklook/commit/13082c78c54302a7bf3f299ae75b5069e965801c))
* **gui:** display companion figures written by the selected job ([a00c510](https://github.com/jpdeleon/quicklook/commit/a00c510f3cfc2c5266d601a3ab41b0bb36b41b28))
* **gui:** multi-sector searches, result figures, and Colab notebooks for each search ([539793d](https://github.com/jpdeleon/quicklook/commit/539793dc2f508e9a3f34b3f0068fde7472d89d9d))
* **gui:** run multi-sector searches and show their companion figures ([59c0fe3](https://github.com/jpdeleon/quicklook/commit/59c0fe32f99ca484de0699c78e181fd01b44c697))
* load the optional precession fitter on demand ([0cc525e](https://github.com/jpdeleon/quicklook/commit/0cc525e8158051d7b0e847197377efc8f0223dec))
* normalize every stitched sector to the same baseline ([6c7577a](https://github.com/jpdeleon/quicklook/commit/6c7577a9b4f204dcbf39c4117497536a2376b024))
* preserve eclipsing-binary mode for skipped searches ([3e1067a](https://github.com/jpdeleon/quicklook/commit/3e1067a20bdaa3ff73534781144dc0dbe995a0dd))
* preserve known stellar errors and handle zero scatter ([fb28aa5](https://github.com/jpdeleon/quicklook/commit/fb28aa5748db387c21e8128ca50ba7efd2bac7c9))
* propagate joint impact-parameter covariance into trend tests ([911e0c4](https://github.com/jpdeleon/quicklook/commit/911e0c4068910f0f3ad9f47c8e59cb646cc54ed7))
* reject unconverged eclipse fits and test signed dilution trends ([0b6f143](https://github.com/jpdeleon/quicklook/commit/0b6f1435bf3b9fa5f0b428d05da5c24785670255))
* stop a linear ephemeris drift from raising t0_offset ([6601a07](https://github.com/jpdeleon/quicklook/commit/6601a07480c1766e28a3c80e5896802210b642e3))
* stop a missing distinct_transit_count from forcing periodic ([6a75833](https://github.com/jpdeleon/quicklook/commit/6a75833e31986f153df328f18580c31488d24052))

## [1.13.0](https://github.com/jpdeleon/quicklook/compare/v1.12.0...v1.13.0) (2026-11-15)


### Features

* broken time axes for multi-sector data in every layout ([360c509](https://github.com/jpdeleon/quicklook/commit/360c509f197915d4860f474741769dc1917668db))
* broken time axes for multi-sector data in every layout ([6d6c367](https://github.com/jpdeleon/quicklook/commit/6d6c3672c06b8c63b5976dd85922dffc991b44e5))
* ql shared-epochs flags single events shared across a batch ([3e57d37](https://github.com/jpdeleon/quicklook/commit/3e57d37b5f4e4ff12b9a8fda2e4f7e77865c1bec))
* red-noise timing errors and TTV vetting ([8a73c53](https://github.com/jpdeleon/quicklook/commit/8a73c531c2a372e0f840050b3b12c72ab4a8b0fe))
* red-noise TTV errors, TTV vetting, and cross-target shared-epoch check ([78acb67](https://github.com/jpdeleon/quicklook/commit/78acb6781c552f309b21732ca80d8b3faa45f1a2))


### Bug Fixes

* drop transits with degenerate timing errors ([304d319](https://github.com/jpdeleon/quicklook/commit/304d31983eaab26595b4bfc2137dc31960412bee))
* drop transits with degenerate timing errors ([7d171b5](https://github.com/jpdeleon/quicklook/commit/7d171b577771bd04239be32fe16123adbdee0c58))
* forward all options in --each-sector runs; rebuild TGLC caches lacking target coords ([62304e3](https://github.com/jpdeleon/quicklook/commit/62304e338ade2f5f1706ff166d20231a73b24576))
* forward every ql run option to --each-sector and --each-pipeline runs ([4b17c4a](https://github.com/jpdeleon/quicklook/commit/4b17c4a1a51faa7e8997c57df712e68db90e8f27))
* let --custom-ephem drive the TTV timing instead of TLS ([ba4752e](https://github.com/jpdeleon/quicklook/commit/ba4752e9119d184f4a5b435a001315b7ca0faea8))
* let --custom-ephem drive the TTV timing instead of TLS ([b282ef3](https://github.com/jpdeleon/quicklook/commit/b282ef361f684b1903473604bdb117377f02cee6))
* make GLS-based detrending tuning actually run ([992e5ff](https://github.com/jpdeleon/quicklook/commit/992e5ff0d161fa47946d03f5136f865602a1d72b))
* make GLS-based detrending tuning actually run ([b87547e](https://github.com/jpdeleon/quicklook/commit/b87547e8f568d7bb88be957994d14112e87b4143))
* rebuild TGLC source caches that lack target coordinates ([ab36077](https://github.com/jpdeleon/quicklook/commit/ab36077faa17839dd88fb063f798be75a891c286))
* refuse to detrend zero-centred or negative flux instead of hanging ([2985dd3](https://github.com/jpdeleon/quicklook/commit/2985dd3da62caa81ef296b79bd54a9ac56123eb0))
* refuse to detrend zero-centred or negative flux instead of hanging ([c9e6c39](https://github.com/jpdeleon/quicklook/commit/c9e6c39a9ce7c326a8bfa10a1ff4570b13356237))
* sort stitched multi-sector light curves by time ([d82e626](https://github.com/jpdeleon/quicklook/commit/d82e626cedaebf47506871cdab68b2f521d6ba36))
* sort stitched multi-sector light curves by time ([08e2c39](https://github.com/jpdeleon/quicklook/commit/08e2c39f083e97586b43d2081d5bd9a7f1116555))

## [1.12.0](https://github.com/jpdeleon/quicklook/compare/v1.11.0...v1.12.0) (2026-11-14)


### Features

* give the single-event search its own wider detrending window ([111f089](https://github.com/jpdeleon/quicklook/commit/111f089c0ed43daebd43c19861d87717c5abd758))
* single-event search detrends with its own wider window ([#42](https://github.com/jpdeleon/quicklook/issues/42) step 3) ([933ad96](https://github.com/jpdeleon/quicklook/commit/933ad96238cebe7e7ecdfc83f17334390c29b0a1))
* TTV diagnostic byproduct figures for active stars (*_ttv.png, *_ttv_transits.png) ([b7dff94](https://github.com/jpdeleon/quicklook/commit/b7dff94bba186c6bcda801ced7581e57d884bf16))
* TTV diagnostic byproduct figures from local-baseline timing on raw flux ([25d5254](https://github.com/jpdeleon/quicklook/commit/25d52541c1a9b7ac933d7bd5ee2bd3eef4e4d008))
* TTV search with per-transit timing fits and O-C significance ([ace7e32](https://github.com/jpdeleon/quicklook/commit/ace7e320bc161ae5f904409f899eeb3be3aa2dfd))
* TTV search with per-transit timing fits and O-C significance ([#42](https://github.com/jpdeleon/quicklook/issues/42) step 5) ([5aec6cb](https://github.com/jpdeleon/quicklook/commit/5aec6cb6470b9fc823ff4249030f94c60b357c9e))


### Bug Fixes

* --custom-ephem crashed with "'tuple' object does not support item ([25d5254](https://github.com/jpdeleon/quicklook/commit/25d52541c1a9b7ac933d7bd5ee2bd3eef4e4d008))
* degenerate TLS fits and edge-of-CCD local TGLC extractions ([b87dd93](https://github.com/jpdeleon/quicklook/commit/b87dd9385a14812364118356a1222f409304a1cd))
* handle scalar per-transit TLS outputs when counting valid transits ([045e2e0](https://github.com/jpdeleon/quicklook/commit/045e2e01bddf0901cdc447e45eb69d0a5fd84a63))
* odd-even plot when no cadences fall in the transit window ([a5ac8f6](https://github.com/jpdeleon/quicklook/commit/a5ac8f6f875c9ee63ad7718881903b90298f0824))
* skip singular cycle-count fits in TTV search ([2cfdc94](https://github.com/jpdeleon/quicklook/commit/2cfdc948d0832b30f06b622a3834c12ae959d0fe))
* summary panel when neighbor-check panels are skipped ([21475cf](https://github.com/jpdeleon/quicklook/commit/21475cfe338d04eddf278dd2e4227610a7e74b8b))
* TGLC hardest bitmask and batch-run robustness ([f7f7fae](https://github.com/jpdeleon/quicklook/commit/f7f7faecda9e1eaa4c9a0df6755252c1bb779978))
* TGLC hardest bitmask and batch-run robustness ([2ff0d59](https://github.com/jpdeleon/quicklook/commit/2ff0d591267dfc109408d0a0da793cc2dcff35b2))

## [1.11.0](https://github.com/jpdeleon/quicklook/compare/v1.10.1...v1.11.0) (2026-11-13)


### Features

* add opt-in single-transit (mono) search with none/mono/periodic classification ([809dbd0](https://github.com/jpdeleon/quicklook/commit/809dbd023f3cd792b503aaed25568016767c7d3f))
* break the time axis between separate sectors in mono/duo panels ([6b9646f](https://github.com/jpdeleon/quicklook/commit/6b9646f7a34f3e2a7478d42239d9e374914437d6))
* pair single events into duotransits with ranked period aliases ([6880468](https://github.com/jpdeleon/quicklook/commit/6880468cfd3bc4ed1f6c27e09e739be363ab0f62))
* pair single events into duotransits with ranked period aliases ([e8e06d0](https://github.com/jpdeleon/quicklook/commit/e8e06d0d05bb2fb3a51d8884e70e39bbb0e4ea3b))
* single-transit (mono) search with none/mono/periodic classification ([bfd7bd4](https://github.com/jpdeleon/quicklook/commit/bfd7bd44a1479d1e04ca8bdadf7eae4bb972c178))

## [1.10.1](https://github.com/jpdeleon/quicklook/compare/v1.10.0...v1.10.1) (2026-11-13)


### Performance Improvements

* cache TLS summary rows so /tls-summary stops hanging the GUI ([2d42a47](https://github.com/jpdeleon/quicklook/commit/2d42a47e32b0c573abcf6e69e30321965cfa1cf7))
* cache TLS summary rows so /tls-summary stops hanging the GUI ([ac45977](https://github.com/jpdeleon/quicklook/commit/ac4597755bdc9307acd3d3b011ef684adf2d8c16))

## [1.10.0](https://github.com/jpdeleon/quicklook/compare/v1.9.0...v1.10.0) (2026-11-12)


### Features

* add TOI-519 sectors 7 and 8 to the TGLC benchmark targets ([fcdff17](https://github.com/jpdeleon/quicklook/commit/fcdff175570c6b9b334165e9e167206e9d865a99))
* benchmark local TGLC light curves against the MAST HLSP ([57ba4f3](https://github.com/jpdeleon/quicklook/commit/57ba4f36c3d4f380aed4ed6c29e0282c22c30010))
* export TGLC quality flags and mask them in ql's local TGLC path ([6c783d7](https://github.com/jpdeleon/quicklook/commit/6c783d7a446938053b168ec415098e52d1d5cb00))
* expose the field-star prior in get_tglc_lc and the TGLC benchmark ([728f6f8](https://github.com/jpdeleon/quicklook/commit/728f6f803c17220740cb3e12c957e0684df2b4c3))


### Bug Fixes

* extract the requested target in get_tglc_lc, not the brightest star ([d1f24ac](https://github.com/jpdeleon/quicklook/commit/d1f24acd02c6ad7a7e171413ad3d63a7af93e7a1))

## [1.9.0](https://github.com/jpdeleon/quicklook/compare/v1.8.0...v1.9.0) (2026-11-11)


### Features

* extend TLS period ceiling to ~baseline and add catalogue epoch check ([242dd97](https://github.com/jpdeleon/quicklook/commit/242dd97e1424246aee03a804154163b53fb0ef36))
* extend TLS period ceiling to ~baseline and add catalogue epoch check ([c7f0db9](https://github.com/jpdeleon/quicklook/commit/c7f0db99de7a15e8f95b1953cec5bd37a7f10613))

## [1.8.0](https://github.com/jpdeleon/quicklook/compare/v1.7.0...v1.8.0) (2026-11-09)


### Features

* neighbor_check option; save Prot_ls and clear failed GLS ([1dc5b1f](https://github.com/jpdeleon/quicklook/commit/1dc5b1f76ccf296edd5f5053aa8707cb2a5c5f46))
* six detection/vetting improvements from gallery false-positive review ([7773344](https://github.com/jpdeleon/quicklook/commit/77733443dcdcd0e970ca416b7794f17bc5624355))


### Bug Fixes

* guard against missing per_transit_count in read-tls summary ([102b089](https://github.com/jpdeleon/quicklook/commit/102b08936b044a584b951cb894e2068a1ec9900a))
* penalize depth_ratio symmetrically in select_best_window ([933df68](https://github.com/jpdeleon/quicklook/commit/933df682350e426b0a8333b7b1cf69d25883e76a))

## [1.7.0](https://github.com/jpdeleon/quicklook/compare/v1.6.0...v1.7.0) (2026-11-05)


### Features

* add --sectors to stitch an explicit set of sectors ([ee3af86](https://github.com/jpdeleon/quicklook/commit/ee3af86038a0ba892a44245da1db14d317a2559b))
* add --sectors to stitch an explicit set of sectors ([508801a](https://github.com/jpdeleon/quicklook/commit/508801ab8025421daeb85e08ebf5719cb36c77ab))
* support --sector all in the run CLI ([dd853f1](https://github.com/jpdeleon/quicklook/commit/dd853f1fc81ad89636b30c5aa44615a0074d503b))
* support --sector all in the run CLI ([cb6ff3d](https://github.com/jpdeleon/quicklook/commit/cb6ff3df47da34e1e393552f203413faea52f2be))


### Bug Fixes

* do not abort run when Simbad query fails ([472b5f3](https://github.com/jpdeleon/quicklook/commit/472b5f378893ce603dc5055c9c936f7c85a12f07))
* do not abort run when Simbad query fails ([3948602](https://github.com/jpdeleon/quicklook/commit/39486023dfb5d201e35069603bcda45cf7655c49))
