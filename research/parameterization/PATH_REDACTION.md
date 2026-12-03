# Redaction of machine-specific paths (December 2026)

Home directories, a cluster account name and the location of a local thesis folder were
replaced by `~`, `USER` and `~/thesis` in the files below. Nothing else changed. Manifests
in this folder keep the SHA-256 recorded when they were written, that is, of the files
before redaction; this table links those values to the files published here.

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `references/reference_catalog.json` | `605e91738f69e0ff73d11f466b36dfa61fd7018bebb2177b4c17fe0429dcd09e` | `14355ca9f87ad28f20cfc8a6896c78d8c9900472022bb57d3578dbe99ab4f661` |
| `references/source_manifest.json` | `53e4f97fd4f7e2af2e523fc0d370157131af01bf4e2acde8c07bb50a5669d6fb` | `be3993f619ef2367299a204306654e1bcd67ffc62dca4ad3c13644515034664d` |
| `reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/QM_EVIDENCE.json` | `b1f16d8d97a5a9011449f90692803f2b6f7ad4d632f9fe5a47a2fee5bca90467` | `257fbb6c3751373830bebb0ca397bbae6fa1513b727c62a21fb4d233de2d8fbc` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/CHARGE_STRATEGY_DIAGNOSTIC_MANIFEST.json` | `dfc2045fae4523f5cac18bf5f1a17427693593da4fa3236892b9f55be2975d62` | `ea5a4de2d118ecc3e3c7f10f3f9f0e36a4063050338f4e557f51ce0f465d9d91` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/FIGURE_MANIFEST.json` | `afd417f220161954a7b539424fc4dc450d4086680a0afc7421a5d84a06d1297d` | `d92bba56ed1c8eb965798b375dc96528cb37ede52d3e990b70030d61bb474c29` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/README.md` | `e059dae9a6bab4906f9255a126623c5bff7dddac08e7c90a8380f1afc9e2af93` | `0d132f1eb85f0840c8fbcb2725f80e705b53e8c192f2f87dbf8bb906c326627d` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/RESP_AMBER_REPORT.html` | `218171d09c99230c2d5c0c6746dba15f211b2f04a05e782b677e3f4fc11669f6` | `bcf941bab64032575c9ff6f603121c324e17911b812b1554b288bc82d6038a54` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/build_html_report.py` | `25a4907bd928e45bbd17dcb0dd37aa7f0360d292d4b6c40b614f0002666695b3` | `58171df18dadca39aca910b77d41c614f0d0195024810e81488f053021a9eb3b` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/comparison.html` | `f6d073b9cf83ef41831ef4bdad3c0146b482e831326627f6147f55e3dfcabf46` | `b1788fff8598f0847517c29f882ad612c06ab35f2769df6881f539a6824c1c4d` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/context_DFT_18/context_analysis.json` | `19f6cb5f5158323a081c67c52e84c0743ba5936f5df9615b53319356414e2cff` | `cb364e6537f5551ecb4b53112b6426e4735c3167557209f91bff41d677fcefdc` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/context_HF_16/context_analysis.json` | `0e544f59cecdda784f52148868a4c00b503bc54c6532151b6edf86d1db7d0dd6` | `06c9892b763034a811a4ba7e28b2b50539a8802b68e7f398aa9149c69b4148c0` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/C54_final_FIT_COMPLETE.json` | `e488b23e2f66ef0599f609ae8562f1ab3a185ff0321f031cacc6169bc24258e5` | `9e0ff2a0105fa957dcc79e3be4149d3825867b8db545f402b04d9e248db13851` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/SCHEDULER_STATUS.json` | `8f045bc351891947dc3883f8f27defbf19f4287c0ff11182af477eca991bf3e8` | `b5dc1f621b4749aa9628eb9709ab8181fbb0316b9ee2c1ff22bd8b7af5d65efd` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/context_DFT_19/context_analysis.json` | `4cce7eed7df35df035fec0f0577c9f8f40fcd1c2fa11872b3ec892440c882e30` | `c1633557ae99f43e4ff0ec0fd8c8fcf2ac434ee073b7c973c21c7974c1ae2587` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/context_DFT_19/input_spec.json` | `857c9b78505ecd549d2323453d8eb491a2dd4bccc944928339dc8ea4cecd3c5d` | `89f03cd38dc1ef8913b5c0f4ea05d666b965f1ad3b1162e7d958d965ee1e88d3` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_001.json` | `70387ad271840f1774adc5118650f2f8773a5bdd9c1f2ddc0fad77a7194ad3b1` | `6aee9e0f201cc4162af492d80f243fe0f87de0675f3b974b63fcd4f034767310` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_002.json` | `bbfcb9dec9e1236cb553f06c3497e603a157b337be164356e118a619e911ff79` | `1bfe77a8bf3adb1f7be6209073021aed82d32e15d0636fc27269fb91374d3450` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/GRAPH_QC.json` | `544f0e7c5efb58974227496f19a5d283e88ee4fb473e1b411b2b984403bb3bb2` | `02a5cbe3aef9932e3afe28d2945a7eac9eaae4f2bbe97639c254f040ab8fb7e6` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/source_and_diagnostic_graphs/GOX935/GRAPH_QC.json` | `ccbbefe1fec013218223a9e7f70522085387dc52d4779546096cc0fc4166440f` | `7f6140e130d9de841f99f0b9cbb80aa65f50c9fb33cb087c1d0180cb7f7f76a0` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/source_and_diagnostic_graphs/REGOX980/GRAPH_QC.json` | `d5b604cb4e46164684e801ba5b9fd3f087e647fcef2abe52d796e0442ed94006` | `5ee80c9b00037897985ecb16726908f59660049cec0b02c913f2b453712e99b0` |
| `reports/DFT_RESP_pristine_control_complete_20261030.json` | `764660bd2d882cc5bc0a8bf8c388022ce66a4826c2ea80a01b9b44c537694a4b` | `4acce3fe86a9f65b5abb3dddcd720a953ad780070bd69d5e7a757c6260f8f564` |
| `reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/BCC_CHARGE_POLICIES.json` | `d7650e7247ded324550b166337301e8783d0731f32327ef4076b13102a8e7cda` | `2cd0fc772ef04944ef39ee4f59256c7b9bd8b5c1799d00a8e836880b627d81d5` |
| `reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/QM_SOURCE_EVIDENCE.json` | `82abeaa624fc73a002a9e1778ec38dd251188c0c0ecc82c76df81fe3367091e8` | `ef63a8a3ab7caf7b0940c59a4447081a92b24f25e3266d8134692143931e9fae` |
| `reports/QM_REFERENCE_VALIDATION_20261104_attempt_001/build_report.py` | `c9ecc4c9f333e4c015efd488a94f130c559536d90da016bc07961aa5b8e25a69` | `8e40e4b972a9c1c4f43e7b77645535022d078ee61c0b6c8ebbad9f401187b2a2` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/EXPANDED_SUBMISSION.json` | `cdc5be91c2f898fc84f0e66eadb4fb009e40a1ef3f4287430ceed2c5a6639dd2` | `d2cc4392cf3419cccbc04773c7abb890864272989493e448cbf612e986b0f94e` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/REPORT_MANIFEST.json` | `b257f96c1bfbfa15f3e1fd02211a6ea3a7b51f6a0b4f685d4a4dac3e67983fa3` | `f2984a8a4e2e56510e88bc272bcee84faf4bbd98959f4d76ed5e9df0f11b308e` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/status_payload.py` | `bd174e12c1157334cd70b6f0ba8ab23a3230fc5441839c6d4e737443e72e6afa` | `aa9be454457ea70ecace4a90ee77b5d73106e9d0b423747f0a0c5a0da9dd67fd` |
| `reports/RESP_ASSUMPTIONS_20261105_attempt_001/extra_loading_context_analysis.json` | `fd44cdeffbb7ac646d7b9c656ba6f2d7327e9cc81daea999c40b55b64f160986` | `c7c93a38d0be94132891767039693339df53755c9418893d481876ab0a80955d` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/SOURCE_SNAPSHOT_MANIFEST.json` | `149c4ee06769791228e2ff71b098878f04d22a426b2d5917ebc049e7f2c88b3c` | `ae76fb175e76f189bc75818f75e9a8db6b7289956180ad016ef2ceff883429ca` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/context_analysis.json` | `96731baf4d469891b580fd6888ed2718aaeb093d3547fc4727cddb12fa615b04` | `400a075f5b7073f149749629d43ee4d79554dda48af8b528c8844a31924caab5` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/dataset.json` | `c67197e4fae149e6d5e90072260d801d3ffb89a494fd66a9423fc1991f3eb891` | `98e7c91f5d584b12028105655ccfdff51fa64efc8e8951b72ac8836aba9cae9a` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/DFT_RESP_CONTEXT_COMPLETE.json` | `b0229799ea2c47d78bb22dff6299e402236dd018faf55d41b413b97088a2d61b` | `b2c2ad025920337cc948f9c9ad52d86ed8e92367f92a406f3e97bc9d9d8e632b` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/SOURCE_SNAPSHOT_MANIFEST.json` | `90849f0ab813b30626a4a122a8d6d1491f41655e3944c99e9c00c9a4fbc30089` | `e84045b417ec12e5c9ee8f07d60366d89b1c2175e47c159d6eca5dc11f0384d9` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/context_analysis.json` | `3ed435835171b0002a657069e9cfef8f7150ab8f8ca82ccd4783ce622da1cef1` | `faefa9509cee44591f8f5ec8e41315c6edd78cabfb57fb783fbff17616c6fc0a` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/dataset.json` | `31fa1074f0b09129aa7122221a77361797ce65e3e3af4b1a9420158a3d1a3fb6` | `fb99227ab5f7edf6e48d115eb6afeb466e8499ad39b09e5c847caa65cd19229d` |
| `reports/RESP_context_DFT_sixteen_controls_20261101_attempt_001/context_analysis.json` | `205616bd1192505239db3dc1c47a9d685d7024f1e0260b6124b8f6c3265bc533` | `758ec302adf802b01c0090dcd2649b076aa8f4126702ee02f0038d1dbf66570c` |
| `reports/RESP_context_DFT_sixteen_controls_20261101_attempt_001/dataset.json` | `0c78907f7ac4dc83a421913482aa36635fc6c00fd21d1808035dd22636715a35` | `6a927e6ce9994854b3b83b84d704b1d236321c1e46261f085c9a02f8d4e0aad4` |
| `reports/RESP_context_HF_diagnostic_20261030/context_analysis.json` | `b22ea07883759564ca76ce28b63b0bd1f4049d46c427e205188a9fcfac363f1c` | `60a173ff058e59d8c3eb46255cfb9464e857b3683cd97a215a8314994de9f010` |
| `reports/RESP_context_HF_diagnostic_20261030_attempt_002/context_analysis.json` | `bde51eb27a9aa7deef018121ec8c7b7cc36f45f3ecf1b71310bfe68d8769d1bf` | `a78a01d71710c8311056e8ea749d4c307fdd65be94cabe4f2e935c1d9e72781a` |
| `reports/RESP_external_capacity_build_QA_20261030.json` | `613ebbad32d4067ff69baa6779128fa0a769ad3c65ba17fbf794cc44dcb5f497` | `baa6f1a13496a55b89d9103b2cf9840dbca8aeb618a9d8bf1471161cf51dcc65` |
| `reports/actual_corrected_GO_angle_audit_20261030.json` | `5ccd6a61d0ee96e7518a1446b66409a6208cbf3547218fcf49e7f6e407cf8139` | `2b20b5d4db7e177cb20c0dab98c51a741ba9ba75b8c9d0f69ce55a9e0a59c6f1` |
| `reports/am1_bcc_dione_native_fallback_diagnostic.json` | `f53fe5728f7be39141e6b3656e853e9ff19b29680db6a0b5f750b1d9375a7984` | `9dc6097563638c8a3b766d04c49209190ca48284926f3e09e7b6f6f746e9f087` |
| `reports/build_sheet_benchmark.py` | `d38dd5bcda150d1cf6214cb0af8c78e7ddb617bc45260daa0c897d6b15b04a32` | `6690040d060b2d4a18ebfc62bbfb40e31aa8a46c7b29db10dfb31f5bf16b0219` |
| `reports/build_sheet_benchmark_after_results.json` | `1118d81f0c42c1069928b9c9cb1f6a8095dd73b493699ceb46b8f623866dc200` | `cec66d94d97492cdcceea9472d3841dc319d904b89afbcc2916a5ef71accec1f` |
| `reports/build_sheet_benchmark_baseline.py` | `8d3fd6f05c991a58eff0948be0620a1e4effb08abadac8c58ee2a78994d6080f` | `f4d89bac3f46c3436e13125ea7a7fc1ef71cc1f06c01776a9afb3f73964e15b9` |
| `reports/build_sheet_benchmark_baseline_results.json` | `bb98aa27fa9a2c697b25b7f0b7d694903c9367302427b13af7b664b44629e00a` | `4ce532085ae4f9861fb179b9b2cf7fdbd89658e75e2c9573950cf8119d163c05` |
| `reports/build_sheet_benchmark_before_results.json` | `3de34019db7df6ded722f2badde7ab8860c5933b554a88730700b7137a54034d` | `0b30eb3d2c10cb7fa5b0b74fc97718bad08e6ca3d468aca2bf98416ae977f3fc` |
| `reports/build_sheet_benchmark_results.json` | `1118d81f0c42c1069928b9c9cb1f6a8095dd73b493699ceb46b8f623866dc200` | `cec66d94d97492cdcceea9472d3841dc319d904b89afbcc2916a5ef71accec1f` |
| `reports/frcmod_audit.json` | `444ab08dd5989fad515bdec729a70df3aefeac1c6b887d7f1c4369c65741fc9c` | `6e0a6fd1aeb33b87bcf9f6e087e6ff897cd143c9215f794a119af6dd51c1b39e` |
| `reports/frcmod_audit_issues.csv` | `ad84bf74741daef0b7e1d971c4d422a490c8d4c2493ec3a7747dc8cba967b45c` | `fd82ba9f2252b6c1ce6d19860e97fabd86937d19307ad482c1ff00a4a868b810` |
| `reports/modular_AM1_BCC_six_model_projection.json` | `e9c40c06efc7d06c199cbddde216173be7cc5c9b13dad8220355c589fc5c59c2` | `285f7d4c10ca51ca3282c6dc7a36cdcebc53d1120937980703cd34e63b34a7e3` |
| `reports/modular_RESP_seven_model_diagnostic_pilot.json` | `11bf6246ab8cd762ee1cb375941c3618a21ebf84f27c8e30a1ea71e5eda498a8` | `621ae1540d80696d0eda4c65bb1cbe3eba06ad1705a10cb1a55a1802d1c4ccb2` |
| `reports/modular_RESP_two_model_diagnostic_pilot.json` | `dbf0916a4b690df8cae2a79e22f45a8b8b0901b30c4626c1c83a505fda79ec25` | `00cb0a15c7bbb4f8203cbaf2f7d018840fc11b68e85c66c1cbbb8367757a9279` |
| `reports/reference_charge_summary.json` | `736983d6fbedb21341dc0c3af9330e8ab7bc063588ea0815c52beba3194aa253` | `d7754d5fae0cf9a476d54d0d69f8de35c9e17d23b1f2e05bc56bd428fc8a1ab3` |
| `reports/source_paths_private_backup.json` | `f70dc4d1342e4371d59b463bf9e1f3a8f6936e0113a7c4e3be8f1a097dc660ac` | `90b60d720788f89e9525b8489000b2a1760ad59f4f86c1e3e1f3c82dbd239ba6` |
