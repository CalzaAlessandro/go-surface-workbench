# Redaction of machine-specific paths (December 2026)

Local and cluster directory layouts, an account name and the location of a local archive
folder were replaced by neutral source labels (`project`, `parameterization-archive`,
`builder-archive`, `cluster-run`, `external-archive`) in the files below; four scripts now
read their root from the environment. Nothing else changed. Manifests
in this folder keep the SHA-256 recorded when they were written, that is, of the files
before redaction; this table links those values to the files published here.

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `references/reference_catalog.json` | `605e91738f69e0ff73d11f466b36dfa61fd7018bebb2177b4c17fe0429dcd09e` | `cc5fa291e8baef6c716b4bd5c7e046897ff5688e2dde95fa139b678eeccb128f` |
| `references/source_manifest.json` | `53e4f97fd4f7e2af2e523fc0d370157131af01bf4e2acde8c07bb50a5669d6fb` | `00bd53ea53aac05dd87e32e8d3f51a2a9f08808498b537865bcd3123382bf251` |
| `reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/QM_EVIDENCE.json` | `b1f16d8d97a5a9011449f90692803f2b6f7ad4d632f9fe5a47a2fee5bca90467` | `f9492d66275f9e0abb172cd4d915fac8062a2b5e3f3a2ccdeaed63748b2cac60` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/CHARGE_STRATEGY_DIAGNOSTIC_MANIFEST.json` | `dfc2045fae4523f5cac18bf5f1a17427693593da4fa3236892b9f55be2975d62` | `aa353aab880c6d9ad0acaf4b098f16d27d75657e23c634af9a6469ebeb3933f5` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/FIGURE_MANIFEST.json` | `afd417f220161954a7b539424fc4dc450d4086680a0afc7421a5d84a06d1297d` | `311932040eb95b7d3e87d78c72c00437e4fdfbb2fff6202766f365b44e9e107c` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/README.md` | `e059dae9a6bab4906f9255a126623c5bff7dddac08e7c90a8380f1afc9e2af93` | `d83f66cb8579805c4610aeafefa8da5a21ef45a87accc18cf6d69d56d284f0f6` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/RESP_AMBER_REPORT.html` | `218171d09c99230c2d5c0c6746dba15f211b2f04a05e782b677e3f4fc11669f6` | `77f32d7c29b5dccc4e7ee1ce86569db967fd80e2a4edddd3ba37389a402aa4d7` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/build_html_report.py` | `25a4907bd928e45bbd17dcb0dd37aa7f0360d292d4b6c40b614f0002666695b3` | `a9e2c9b7aff168aea7cfbeb86296aa493250eec31dda34dbeec495c66e3a3f1f` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/comparison.html` | `f6d073b9cf83ef41831ef4bdad3c0146b482e831326627f6147f55e3dfcabf46` | `5e4921a3e612a4f5f7e662058d08ca199df069c1f8c994e0570c0326ae32f261` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/context_DFT_18/context_analysis.json` | `19f6cb5f5158323a081c67c52e84c0743ba5936f5df9615b53319356414e2cff` | `7fbb6ec688144232524d379544b39338baa036db17f17cf6d63d7ba8ec418d62` |
| `reports/CHARGE_COMPARISON_20261103_attempt_001/context_HF_16/context_analysis.json` | `0e544f59cecdda784f52148868a4c00b503bc54c6532151b6edf86d1db7d0dd6` | `98ad40707d3320ae11b7b97e89e85e5576b0383e8eb686befcda0657c83f5deb` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/C54_final_FIT_COMPLETE.json` | `e488b23e2f66ef0599f609ae8562f1ab3a185ff0321f031cacc6169bc24258e5` | `935f1347f6e7e006be5b161aa6f2842a3a309c509b4be3a388e7819c5f96d248` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/SCHEDULER_STATUS.json` | `8f045bc351891947dc3883f8f27defbf19f4287c0ff11182af477eca991bf3e8` | `b5dc1f621b4749aa9628eb9709ab8181fbb0316b9ee2c1ff22bd8b7af5d65efd` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/context_DFT_19/context_analysis.json` | `4cce7eed7df35df035fec0f0577c9f8f40fcd1c2fa11872b3ec892440c882e30` | `2eed473194a271c9ea38ac9ddf3fc574115d054181adb724726ea8a602240f42` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/context_DFT_19/input_spec.json` | `857c9b78505ecd549d2323453d8eb491a2dd4bccc944928339dc8ea4cecd3c5d` | `88dcaadb1f770c63808d96f32a27db9105998de27e6709f5916474751f4c8c05` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_001.json` | `70387ad271840f1774adc5118650f2f8773a5bdd9c1f2ddc0fad77a7194ad3b1` | `2f5e6401acd88613e082fbbc2a0a33e236541ce7fe0fe36207c11e74d57a28a9` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_002.json` | `bbfcb9dec9e1236cb553f06c3497e603a157b337be164356e118a619e911ff79` | `b86bbd4900b4cbc8473187ad2bc6bcb69c6d11e64dbe98096f556579369f55c7` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/GRAPH_QC.json` | `544f0e7c5efb58974227496f19a5d283e88ee4fb473e1b411b2b984403bb3bb2` | `db1ef75afb6514466c20201ff10fa8028b5a3518db9da4aeefe87b90b972bd9a` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/source_and_diagnostic_graphs/GOX935/GRAPH_QC.json` | `ccbbefe1fec013218223a9e7f70522085387dc52d4779546096cc0fc4166440f` | `0dca98f31b894739cd673624819f155287580ce74599f675895ea95a8a384759` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/source_and_diagnostic_graphs/REGOX980/GRAPH_QC.json` | `d5b604cb4e46164684e801ba5b9fd3f087e647fcef2abe52d796e0442ed94006` | `9e96424fc6fa16336bd77bc1199aa48e1903d8ca3522b28e4ce8a108f37b7cf9` |
| `reports/DFT_RESP_pristine_control_complete_20261030.json` | `764660bd2d882cc5bc0a8bf8c388022ce66a4826c2ea80a01b9b44c537694a4b` | `0ea25a191bffcc38c6751a30f48cb668534f1d5f2ab8edbf32d5f570fa34347f` |
| `reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/BCC_CHARGE_POLICIES.json` | `d7650e7247ded324550b166337301e8783d0731f32327ef4076b13102a8e7cda` | `57fe98fe0d17e3c0a8285d7227be61e95f0c0e3f3d7a11d38cff7f42e507deab` |
| `reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/QM_SOURCE_EVIDENCE.json` | `82abeaa624fc73a002a9e1778ec38dd251188c0c0ecc82c76df81fe3367091e8` | `eacf7866add76463d3df35015ad6c99296852afeccb9146335f72cc83bbf015f` |
| `reports/QM_REFERENCE_VALIDATION_20261104_attempt_001/build_report.py` | `c9ecc4c9f333e4c015efd488a94f130c559536d90da016bc07961aa5b8e25a69` | `ca6cd76255e042f34ad577eca98dccf99cb7813952432ce236dee6216374f459` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/EXPANDED_SUBMISSION.json` | `cdc5be91c2f898fc84f0e66eadb4fb009e40a1ef3f4287430ceed2c5a6639dd2` | `d7d83987cd721b9bc62dffbfb11bb957d77aac30bc41521d3a7307feba7db119` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/REPORT_MANIFEST.json` | `b257f96c1bfbfa15f3e1fd02211a6ea3a7b51f6a0b4f685d4a4dac3e67983fa3` | `448fcd3aff1e63e8ceac06c705c84a502d96655f80f26d744d36c575049e1c16` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/status_payload.py` | `bd174e12c1157334cd70b6f0ba8ab23a3230fc5441839c6d4e737443e72e6afa` | `aa9be454457ea70ecace4a90ee77b5d73106e9d0b423747f0a0c5a0da9dd67fd` |
| `reports/RESP_ASSUMPTIONS_20261105_attempt_001/extra_loading_context_analysis.json` | `fd44cdeffbb7ac646d7b9c656ba6f2d7327e9cc81daea999c40b55b64f160986` | `0ae37a45fef51d7d8f26c974d706feeb0dd8fed34f0a9857ec38a4bfeadb16d5` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/SOURCE_SNAPSHOT_MANIFEST.json` | `149c4ee06769791228e2ff71b098878f04d22a426b2d5917ebc049e7f2c88b3c` | `9c3bab0f009c82a095b9cb792a32b6a0ce41c1ea0a24e1caa7c60fba94ab0c09` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/context_analysis.json` | `96731baf4d469891b580fd6888ed2718aaeb093d3547fc4727cddb12fa615b04` | `be041072546674b4518a389042074ee9d53a7af73b9f0ba6531b0bf464bc583c` |
| `reports/RESP_context_DFT_partial_20261030_attempt_001/dataset.json` | `c67197e4fae149e6d5e90072260d801d3ffb89a494fd66a9423fc1991f3eb891` | `081446795b79c757891c1776fdb1c467b4b63e599adfa305160a926bfcd9bd09` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/DFT_RESP_CONTEXT_COMPLETE.json` | `b0229799ea2c47d78bb22dff6299e402236dd018faf55d41b413b97088a2d61b` | `9d01d463b2aacc0f60aa7999b15acd73463976d45c6cb6afc476ffdebe2dbbf1` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/SOURCE_SNAPSHOT_MANIFEST.json` | `90849f0ab813b30626a4a122a8d6d1491f41655e3944c99e9c00c9a4fbc30089` | `1396dad6700be99b77a01a2011dd1877b019906e0eedbf18b6375d5f92cb816e` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/context_analysis.json` | `3ed435835171b0002a657069e9cfef8f7150ab8f8ca82ccd4783ce622da1cef1` | `841434c5fafc7647318704055e71a543e5afc2396e8a6315c92c9b190ebb7b78` |
| `reports/RESP_context_DFT_seven_controls_20261030_attempt_001/dataset.json` | `31fa1074f0b09129aa7122221a77361797ce65e3e3af4b1a9420158a3d1a3fb6` | `94e73f9932e99a5e8c1b9157564b9fc3294196d95b9ef251d97b65244b6ddd4b` |
| `reports/RESP_context_DFT_sixteen_controls_20261101_attempt_001/context_analysis.json` | `205616bd1192505239db3dc1c47a9d685d7024f1e0260b6124b8f6c3265bc533` | `56412c4a382e7b6de89b215e77116f085d5cd95101a7f4d41bb6ef3432b9fa90` |
| `reports/RESP_context_DFT_sixteen_controls_20261101_attempt_001/dataset.json` | `0c78907f7ac4dc83a421913482aa36635fc6c00fd21d1808035dd22636715a35` | `1a1b089ccc09b44afa841d5f2e9ae9814812e067c588ee63c0a4ea90aa9a0a24` |
| `reports/RESP_context_HF_diagnostic_20261030/context_analysis.json` | `b22ea07883759564ca76ce28b63b0bd1f4049d46c427e205188a9fcfac363f1c` | `244b9176009c2c9a8037b7ba4dcab57a181361f3f469d03ed61e163318ab2fbd` |
| `reports/RESP_context_HF_diagnostic_20261030_attempt_002/context_analysis.json` | `bde51eb27a9aa7deef018121ec8c7b7cc36f45f3ecf1b71310bfe68d8769d1bf` | `9c29f63bef96d86c88013fe351f252afe8441d411307ef516d4aeb3a6d764cbe` |
| `reports/RESP_external_capacity_build_QA_20261030.json` | `613ebbad32d4067ff69baa6779128fa0a769ad3c65ba17fbf794cc44dcb5f497` | `345dc7a9e3a6bfb6ff83fd36cdb8712c70e7a74fdc28af396db2f906b0ae2b75` |
| `reports/actual_corrected_GO_angle_audit_20261030.json` | `5ccd6a61d0ee96e7518a1446b66409a6208cbf3547218fcf49e7f6e407cf8139` | `bfd88ab49de0d4474a8a5ce70b081ca327dd15b8bb7bc27a82a8e5d427f4a19d` |
| `reports/am1_bcc_dione_native_fallback_diagnostic.json` | `f53fe5728f7be39141e6b3656e853e9ff19b29680db6a0b5f750b1d9375a7984` | `c562c42ff496793387d81974f201f46eecfc560a1ab11bd43e1719a0e37872e3` |
| `reports/build_sheet_benchmark.py` | `d38dd5bcda150d1cf6214cb0af8c78e7ddb617bc45260daa0c897d6b15b04a32` | `70c160bd56dd86c3b95a4cf3ae502bece66d032907fee74844e5c75f14c6a9b3` |
| `reports/build_sheet_benchmark_after_results.json` | `1118d81f0c42c1069928b9c9cb1f6a8095dd73b493699ceb46b8f623866dc200` | `fe90dc4c520e720aeab00ab616526f37fbed5c52e6feb8dac88f81df499a70a2` |
| `reports/build_sheet_benchmark_baseline.py` | `8d3fd6f05c991a58eff0948be0620a1e4effb08abadac8c58ee2a78994d6080f` | `c01f572c9c16dd579df9bdf923e4378a194bee3f5d6632133b707a88c1f33c5b` |
| `reports/build_sheet_benchmark_baseline_results.json` | `bb98aa27fa9a2c697b25b7f0b7d694903c9367302427b13af7b664b44629e00a` | `b937d2b68f8e61a8f7a85b1a2e9e13a3aea102192a4448fd07f7cb261e2efa04` |
| `reports/build_sheet_benchmark_before_results.json` | `3de34019db7df6ded722f2badde7ab8860c5933b554a88730700b7137a54034d` | `6efaef1f80769c281c6b8343eb04be6b1b889b1b3fddd8883cbc1fa040b5c3a1` |
| `reports/build_sheet_benchmark_results.json` | `1118d81f0c42c1069928b9c9cb1f6a8095dd73b493699ceb46b8f623866dc200` | `fe90dc4c520e720aeab00ab616526f37fbed5c52e6feb8dac88f81df499a70a2` |
| `reports/frcmod_audit.json` | `444ab08dd5989fad515bdec729a70df3aefeac1c6b887d7f1c4369c65741fc9c` | `db23a96be403be04a1fe79c8f93eadeb4bedf3a1a4fccb0a173174afbc273ee1` |
| `reports/frcmod_audit_issues.csv` | `ad84bf74741daef0b7e1d971c4d422a490c8d4c2493ec3a7747dc8cba967b45c` | `acfcc34adf11c7e141047228e23cf0e556c6634702311eb5dbf7bc3bccb4e83d` |
| `reports/modular_AM1_BCC_six_model_projection.json` | `e9c40c06efc7d06c199cbddde216173be7cc5c9b13dad8220355c589fc5c59c2` | `0fd1c9620857aa3a91bbc921417bfb2d40970d6410e64c3785f9639bc1e71747` |
| `reports/modular_RESP_seven_model_diagnostic_pilot.json` | `11bf6246ab8cd762ee1cb375941c3618a21ebf84f27c8e30a1ea71e5eda498a8` | `10d45b38629441c2aef19e730b7be91b3cf3a3682b59724012719ef3f32a12c4` |
| `reports/modular_RESP_two_model_diagnostic_pilot.json` | `dbf0916a4b690df8cae2a79e22f45a8b8b0901b30c4626c1c83a505fda79ec25` | `d93b7269d80f3eb51c465cd55280c0888ad528dc4aacc123afffa8998da75eae` |
| `reports/reference_charge_summary.json` | `736983d6fbedb21341dc0c3af9330e8ab7bc063588ea0815c52beba3194aa253` | `9c5bbbdff5c2745596b948036109d50551cf255cb32833b6e60b4d2f596eac6f` |
| `reports/source_paths_private_backup.json` | `f70dc4d1342e4371d59b463bf9e1f3a8f6936e0113a7c4e3be8f1a097dc660ac` | `fc6db30619800ba8d7a0511d8e25e2d9cb48ce182e5d73ab7674b69643a0b18a` |

## Attribution comments

A personal name in parameter comments (and in the reports that copy them) was replaced by
`prior-set` in the files below. Parameter values are unchanged. Records written earlier keep
the SHA-256 of the files before this change.

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `research/parameterization/reports/FRCMOD_COMPARISON_20261105_attempt_001/numeric_flags.csv` | `83a917c68c58ff80ec0d3c3f454b16c5314f18e29034eb194b4b37c439085dee` | `f2c6ba18197700a70474b77ce1731262e6a38990ad19ab70148e76e3d0f60539` |
| `research/parameterization/reports/FRCMOD_COMPARISON_20261105_attempt_001/numeric_report.html` | `ecaf7de37daed97309e1b78fd09517053542418e09e600626424a896ab314da3` | `174e51629ed5e013db0a61d06dbcfced6097c833ffc08c298556ce69d9e5c094` |
| `research/parameterization/reports/FRCMOD_COMPARISON_20261105_attempt_001/numeric_terms.csv` | `12b6b9c672311f8f9b360e03845ccf5d3a3c2d2a53e9c16b5484a5a487f06269` | `69c88ba1877a70727571e968a13976b6c4a7e459790d2a136812a59dbe89689d` |
| `research/parameterization/reports/frcmod_audit.json` | `db23a96be403be04a1fe79c8f93eadeb4bedf3a1a4fccb0a173174afbc273ee1` | `e19592dcf72221e9e79da9ea7d18446cad7ee3f261e859ef2bd5d29b9bfc95ec` |
| `research/parameterization/reports/frcmod_audit_issues.csv` | `acfcc34adf11c7e141047228e23cf0e556c6634702311eb5dbf7bc3bccb4e83d` | `d51090c574d49f1e3702e2f462f37d7489872cb59198f019a4fe00c8aa121b11` |
| `resources/reference/current/GO_gaff2_old.frcmod` | `6da950e0c2d5688f49cf0d968cc45f7333abde7d6cfd04f1872b1455b21b1389` | `3a1670159f5819114400fcaf1ba8cd95c42fd36b5ecb159a856fa53fa5d169a9` |
| `resources/reference/old/gox.frcmod` | `e9187db500c12fb7dcc3182cda699aba58be4b58a7ee0bc574cd5c88cee17dd1` | `01c2824da4b3b7304317218876dd3a42d8cc384e950cb8388e33baed99bdc27f` |
| `resources/reference/old/rgo.frcmod` | `43c0d3a06cb02bd2bbf135f9519d34e090e9054ed4b30863404a2a22baaccca3` | `5a782215dac053e765452dd332ed53822f23077c7e94246bed2cfdc65d72d619` |

## Scheduler identifiers

Job numbers, node, partition and queue-policy names and a numeric user id were replaced by
neutral labels (`job01`, `node-a`, `cluster-partition`, `cluster-qos`) in the report and the raw
scheduler records below; the same label denotes the same job or node in all of them. States, elapsed
times and exit codes are unchanged, and `status_payload.py` now reads its directory and job
numbers from the environment. Where a file also appears in a table above, the values here supersede the one
listed there as "after".

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `reports/QM_SQE_UPDATE_20261104_attempt_001/SCHEDULER_STATUS.json` | `5f3080585c51578c0f78ca70edf5fcd13f05dddb7c9250a1208b026e72b356d6` | `a6d2fc6d139cb3a96fa9752236ccfc8f25fb62b3f1db57dbeb4615dce2c5653f` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/EXPANDED_SUBMISSION.json` | `d7d83987cd721b9bc62dffbfb11bb957d77aac30bc41521d3a7307feba7db119` | `b04c44d06a520e6935c8cf38578053c218f7403dbc7ace11a3982bff6bc5087b` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/status_payload.py` | `aa9be454457ea70ecace4a90ee77b5d73106e9d0b423747f0a0c5a0da9dd67fd` | `bfe31d0c243266ec69ebeef8d5977cff7e0712e2c521e4e401084953ff9a2f66` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_001.json` | `2f5e6401acd88613e082fbbc2a0a33e236541ce7fe0fe36207c11e74d57a28a9` | `0b298381ea04868e53af2a711e59f422b6e45adf6f5960f5ce09cf8576ba16e2` |
| `reports/CHARGE_SCOPE_LIVE_STATUS_20261030_attempt_002.json` | `b86bbd4900b4cbc8473187ad2bc6bcb69c6d11e64dbe98096f556579369f55c7` | `b532c9aa80d245ed24bce6635132bc4a304b6323aa3869248e5e36b06ddc163e` |
| `reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/SCHEDULER_STATUS.json` | `b5dc1f621b4749aa9628eb9709ab8181fbb0316b9ee2c1ff22bd8b7af5d65efd` | `092071d319a9f633d2eca83dcdfdd32820cd0b944f347ab19863b68defd35431` |
| `reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/SCHEDULER_STATUS.json` | `3ff3a1de23c2725ee4c6c57b5475aecb090ee3e2953acb46c7d7865ff14a0446` | `a5e34e7827e24e8e3992db88bd0b6a7cdde7944ac91ffc676314beac9119d561` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/REPORT.html` | `bbad8133d324bd55ffa8a35c0b6f2d26e0723e751a66b28bc11c9d680ab55f10` | `8fe7ead0f4aab3c8b46344f27c1aa745441a2010b6e0e3fcfcba7f8120ef8547` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/build_report.py` | `f203f4a164fda6c419acd85ab15e256adc340eaa76eba7cd85ff266ae5fa40c7` | `5441aa0b378170433c537e3fb9f69ec139ccbed948bdd9d4ba3768585190b5bf` |

### Remaining documents, scripts and fixtures

The same labels were then applied to the job numbers quoted in all other tracked documents,
scripts and test fixtures, and partition and queue-policy names were removed from the scripts;
the two submission helpers now use `GO_SLURM_PARTITION` or the scheduler's default partition.
Paths in this table are from the repository root. Where a file also appears in a table
above, the values here supersede it.

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `docs/ALIGNMENT.md` | `4fdd09b5b5b63c3372cb35f893e4e613b3801647e9e3473b8b04eae3df3687cb` | `c44429111e8bc49e77e916aa73494acb8043597fe3a14937b53e934c40ea1a77` |
| `docs/WORK_STATUS.md` | `b4de705d5dd4673aced80a5b9e33c5dd510be33c353df6ec24e5187cecec893f` | `3df25e62ed8080a5b20af127b3f5df5651832ae8bb47d4b5372db7c6fcab5498` |
| `research/parameterization/README.md` | `9aa057faa33b7bedd80cb4b30e5866ab62b557ef67e27caff6883698a2880065` | `46574819d09a42b793d2bf183fd2c13880f03e30ac3a4e3d52abdc36924b36f5` |
| `research/parameterization/docs/ENVIRONMENT_RESP_PILOT_20261105.md` | `e49614731b9b3ef6ace74faf031244cd02abbc63b2b4e395cd267c299225ac14` | `d73ce59e97462b593e45f73f800c1f74ec94501f70e3852cfd45a485f48af45c` |
| `research/parameterization/docs/HF_ON_DFT_PILOT_PLAN.md` | `ee00bbb2b7f8e1ae55ea7065d8f9aeeee41dcc5b940725ceed0c83897496d255` | `4486360b6836c00bbda8eb1675bbbe63b7a0f1e33c20dbb58fbac8d1cfd36ee4` |
| `research/parameterization/docs/INTERIM_RESULTS.md` | `0c1af8ef56ee67046dc65b2f8dc75abe260d1590b7b1cdc97116c051f5d297af` | `b13b38e3a76d8605907c9732b959819147fe941d54b85adb4d4fbfc6954748c8` |
| `research/parameterization/docs/QM_REFERENCE_VALIDATION_PLAN_20261104.md` | `a6f9bf2142960f3b4c34f96226cb7ff5666f772ed41a6908722be5c09366f7d3` | `628accce414b9b25422acd7ff712a6b82e3b0fb1968e87574e372ff8aa8f049d` |
| `research/parameterization/docs/QM_SQE_EXPERIMENTS_20261103.md` | `ddc606019006fb8cde229be9b4b80e2911519fa1c6ddf58270f0775ce1f17f1b` | `369b6ad1fa0bf94b4e3e4170e6cce8dd7da1c4940952577753e96c488191a6ce` |
| `research/parameterization/docs/SQE_HF_RESP_PILOT_20261104.md` | `249cd885ae6e9bdbd1ab9b89d38875e196e61e4263f6a675bc53f8eccde092b5` | `88cf671127c80cab7fad968eae968c0e8ef6156e6309bbc961f30b42906f83a4` |
| `research/parameterization/examples/dft_bonded_reference/run.slurm` | `6ac608a81944325d5c4cb7bd4f010d868d074baab1fb8e244fc84dde28d16236` | `9fbbb74b4b91ce5a5968e1eb294d174a334e705b5558e25976f7aa5380b83979` |
| `research/parameterization/experiments/qm_reference_20261104/prepare_campaign.py` | `c9cda2c20a405444df268d916c9659fa20977f1d6eb26deca72d6844689da7f6` | `aa5338a349b4d97ed3feafb0eda461173cc542478e22096297eabc8f599db67b` |
| `research/parameterization/reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/REPORT.html` | `e1bd1ba7f4b121e3784e3c25dd63c7c2a2aadf419024ddf6d15f025bd4b96293` | `57ccbf18d55308cb3fd59ab00f9117921dbbf3bcd362a68fe9ea538720661bf3` |
| `research/parameterization/reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/SUMMARY.json` | `cbea5badfe8715c8f1a0f745cd63c7bf9cdabab087db52e05cc7213bf1f22f64` | `f66293534329cf8d56f1e3d346d2ef4531470f11d7323d2f8f13dc4a09d3944b` |
| `research/parameterization/reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/build_report.py` | `343a6796e4f1cc6a867b9cc1f940334338277148121ea7f5cd94ed2b13327e78` | `17f32943e85714b3b700fc9f04199f7480dbb6b5dfda72f697de89043850c7d5` |
| `research/parameterization/reports/AMBERGO_QM_BENCHMARK_20261104_attempt_001/comparison.html` | `e72963ca0ac8a65b9ab09264c2a7df90d060a5c3283cb3b34c226735399e7566` | `c2d2824b2aed008aff57e05de0baf3474c8c31b25665ed6d1f48f1cf12be83ce` |
| `research/parameterization/reports/CAMPAIGN_STATUS.json` | `3685de5224248c5945001b12cf81ff5b58944c631c90fd258795c04bc615fb26` | `fc941f75e4cce0e1018d995fc1ae35c55f11a8a923c428f339bf03e8da52a51c` |
| `research/parameterization/reports/CHARGE_COMPARISON_20261103_attempt_001/README.md` | `d83f66cb8579805c4610aeafefa8da5a21ef45a87accc18cf6d69d56d284f0f6` | `d25d23b86a7ed599a20862a37d575ccece49ac8b7de918bd8444d2c66d9f3db3` |
| `research/parameterization/reports/CHARGE_COMPARISON_20261103_attempt_001/RESP_AMBER_REPORT.html` | `77f32d7c29b5dccc4e7ee1ce86569db967fd80e2a4edddd3ba37389a402aa4d7` | `f734c99535b359929c47dfcce56a5a149d83be3ce4b7df58fb6f8d6f54e471ec` |
| `research/parameterization/reports/CHARGE_COMPARISON_20261103_attempt_001/build_html_report.py` | `a9e2c9b7aff168aea7cfbeb86296aa493250eec31dda34dbeec495c66e3a3f1f` | `9fa4e437ef813d0979fe040338b88f8853c559feb1897921a1c7666b07c5cecd` |
| `research/parameterization/reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/REPORT.html` | `1bcd126f66910add1b59062bf995d8c32dc9d2071ff7f49e0049cdd7c22cc070` | `8e56ba750abe37b48dccab91893a5e512d8fdd6f939d6cb04cfb642d87141450` |
| `research/parameterization/reports/CHARGE_CONTROLS_UPDATE_20261103_attempt_001/build_report.py` | `a596838b42151838bca6d5508e63dd3d8a635ebb949eed9704a9e4ea678030ee` | `5b68d419c563e39df5a019ededba1847bfb33b4a09263970c8ab24a8d82f7829` |
| `research/parameterization/reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/REPORT.html` | `aeaa0de41533af7c2d51ead7eb48bf73fe6d10176afdde1ea5e3728e960e855b` | `a2dbf6c27abcfe4dc53721cccd7cc11d274cabbff3afdb90c5b837394ccc6dbf` |
| `research/parameterization/reports/CORRECTED_SHEETS_CHARGE_CONTROL_20261103_attempt_001/build_report.py` | `59da70b069ac62e2b4f818a97d9e651cf5317d574735aa44aaf9dfa012ef4dca` | `ed9492643195d733c6f57a0d581b915f4ada1a4b74771462a581669bfaeee92d` |
| `research/parameterization/reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/REPORT.html` | `c711cfece58df3429ba1decac7f416a92af305ccdbdfd8c7d47222195975f8df` | `fa954d3acb45fb40f3f16f906f6366be0074a74891ab4514314fab24b40e0799` |
| `research/parameterization/reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/SUMMARY.json` | `230d8fce610e54cb4039fee6d2d09eae4b78611c300904f54619687fa121f7b6` | `0cf402a9d13a5f55dadbc7d9810bbd99056f6b49d9a7255819a5c00e51bb09b7` |
| `research/parameterization/reports/DIRECT_QM_ESP_LITERATURE_20261104_attempt_001/build_report.py` | `c255d2f20c2a4fd5eb1d584b38940bb7bfac509d1193498002166c9ea271c546` | `3720a638bacd28799eaff45d3f1bbaf04448aad7e544a26f8b1b5a46a1c6e4ab` |
| `research/parameterization/reports/ENVIRONMENT_RESP_20261105_attempt_001/REPORT.html` | `cad68afa8ea299956ebde7ef96d8cd428de2fb6161b5133249852e8fdbb28729` | `7cbcf9f3863559dee7ee36ff37ae95894e6831224045dfbe9c029b28facdd246` |
| `research/parameterization/reports/ENVIRONMENT_RESP_20261105_attempt_001/SUMMARY.json` | `8a422d74bd68e8ad1fb30b4f4c289ecdb1d26b64b2ed5af3db80744351c7da89` | `2c208cc9aeae69e74254fb18c3c7790a738f928bf0dfe8ed808d4d3aa75462bb` |
| `research/parameterization/reports/ENVIRONMENT_RESP_20261105_attempt_001/build_report.py` | `fb6b9d5f05f0da7ece92c47f38f02b2c7e15d541aae65b1505a4a838c71b5cd3` | `7a7c4a7f97a5b6207619dff7e9239b06299d741f5702209537c175eb29ebbff9` |
| `research/parameterization/reports/ESPALOMA_CONTROL_20261103_attempt_001/REPORT.html` | `5915e72985441d7f063ca85232e240b336994c69c289c6ec5ca11fd30da93061` | `028eb718267297026e0c32796b866fb74b3bf17bd90775d254f0e75b28a7d9bd` |
| `research/parameterization/reports/ESPALOMA_CONTROL_20261103_attempt_001/create_report.py` | `e130559179c4a9609fb2f60022045f74651aef5dd2f871e854abd2b153dbd9d1` | `fdbf2df6adcb8902de409bc3e5031fa002389cca768e5a040423185bd1ad9c4c` |
| `research/parameterization/reports/ESPALOMA_CONTROL_20261103_attempt_001/run.slurm` | `2be3e9d09a88882a7f7f49dd6b1d148c162e51095805676560fc32bf6c8e4a42` | `951b8ac1e77de53d8b45d265b537649d5e6953a3840058d61eb6d3baef124bc1` |
| `research/parameterization/reports/EXPANDED_BCC_NAGL_COMPARISON_20261105_attempt_001/SUMMARY.json` | `6b3c4005dcdfb0a8f1ee567dcc84852ce6007515b1e0ba77c305b776ee194bdc` | `85f3ee5ed395b88b4a07f36367aae9725c2053833fb828ce214f5b293c2a6a26` |
| `research/parameterization/reports/EXPANDED_BCC_NAGL_COMPARISON_20261105_attempt_001/build_report.py` | `6fe8cb8faee4d29312fba6f8a49f382fbb8b52c8f0640d85b2eb758e8da97d9a` | `6c0769b5c26312cf43247a8966ba42166ec304acc0c87370ff3ad7382c95435e` |
| `research/parameterization/reports/QM_REFERENCE_VALIDATION_20261104_attempt_001/REPORT.html` | `23b17ed299410dd2505a80f8eaa2e4384f98086627f787c6b6062a68a6fe94a6` | `c7719c4941da9f3d4250252518b01c27eca9ecba02d2761f70dc96bfc05c62c7` |
| `research/parameterization/reports/QM_REFERENCE_VALIDATION_20261104_attempt_001/SUMMARY.json` | `214e630e8c1a2282ffae726d0061bed1f191f6085b40e98b33737276003336d9` | `22616659eea1829770a878669a6dae689ec61bb8a3313e2216c89594b4fb0691` |
| `research/parameterization/reports/QM_REFERENCE_VALIDATION_20261104_attempt_001/build_report.py` | `ca6cd76255e042f34ad577eca98dccf99cb7813952432ce236dee6216374f459` | `a55a81b620a0d6730e9efdfd9923affd07ad32788ebb0d0ba71eb86033505446` |
| `research/parameterization/reports/RESP_context_DFT_sixteen_controls_20261101_attempt_001/README.md` | `c4610431369a14d3495aca91d527d740b9164a41637443dbe2057f7906e6a6a4` | `829b590a371be2f52549ae94ab269cad5288f2743d45c684bbcf655f9436054d` |
| `research/parameterization/reports/dft_bonded_reference_QA_20261030.json` | `172968580f78d5a647c7b06df1a75b537e757b186b8422383871865676a4a20e` | `a5c131ea366dfe90af97e698ae097e9d1cac401388179860834e9508186e0cf6` |
| `research/parameterization/src/go_param/alternatives.py` | `06b5954152d21e397f50d7f6b5cd844fd8163afbbb630dee27746697b74677bf` | `21d757888cf6606ee08bd939a9cb1fc7dd5c4b52f3347f94dd28344d98bb890b` |
| `research/parameterization/src/go_param/pipeline.py` | `b6642e90febcc8062bf19c3b9c1a600eadb144fb35e1aa53e1c88798e0208258` | `e02c9b76d5f1025b9569a8f104a5a2798dd70cd172a6ae3d11e7de14c2a6a952` |
| `research/parameterization/src/go_param/reference_campaign.py` | `a4fe17f689667fce36d322b4a36a3ff9867a67e8956b06b59c7bd554dc70e375` | `acc34daf3aeb07c595241e35177cb9a67a3d8810408f4bf28782b9ae34f715eb` |
| `research/parameterization/tests/fixtures/reference_qm/PROVENANCE.json` | `455ae76af48605e3ace6c3e088d7229a20e557c981fe45039cee4db79bfacdfa` | `5351cab06f7dfeab487aec31c6e4d2702b1989fa9ff008b5d0f0d8eb57f26443` |

`prepare_campaign.py` was edited afterwards so that the queue directives are written only when
`GO_SLURM_PARTITION` or `GO_SLURM_QOS` are set; the value above is that of the published file.

## Later wording changes (December 2026)

Labels and descriptions of the legacy fragment libraries were made neutral, and two entries
and one path listing were removed. No numerical result changed. For the files below the
first table's last column refers to the version before this change.

| file | SHA-256 before | SHA-256 after |
|---|---|---|
| `README.md` | `46574819d09a42b793d2bf183fd2c13880f03e30ac3a4e3d52abdc36924b36f5` | `fe448479641f399770fa2c31a969d3f5e3bcd00768fa7855598cf66258dba81e` |
| `SNAPSHOT_SCOPE.md` | `d63a9f880a2ba690b2b1e10834810424bcd864aab90e33374edc42c27c4923a8` | `425718d2061fcc8f7a2d20b1467086fbd07d21b54315b8e13aa38a4ff735d38a` |
| `docs/ASSUMPTIONS_LITERATURE_ASSESSMENT.md` | `f2a48b5fdbb418674ec7d643a6479b9e2ae0da15daecaa936466aacbbb5247c2` | `e08e9b526f8649447723ece850da501df5f8a89b4b7b46436d53dec58f132b0b` |
| `docs/CONTEXT_DEPENDENT_CHARGES.md` | `a2a16adc758f69221023e956feb096127f5ddaf090330013e8c1a8dd56165ec5` | `66c2b85789d66e327773f519240f9feaa5df99dbc8f16b0997455de17b04a4b3` |
| `docs/FORCE_FIELD_CANDIDATES.md` | `470570ea7aad3f46b0be46cd1bbad931bacc83d8bc3339e840c80c0318a0832d` | `c089b56af5f4fb69faf9b242d2f9a6f60e651996fc50d20a43856668d78a51ef` |
| `docs/FRCMOD_AUDIT.md` | `86843d9c34b8fbc73e1c7fb6b0ffdf04f7b63e26c5d04f767d8b68cbf3e77c29` | `00b1d92304248705eba324d59d2d9e2a4919ea6e168b2cf5a397b0d7f7b7c952` |
| `docs/MODULAR_RESP_PROTOCOL.md` | `7a94bb7429b22367524b36f8439c91b1afee77a2063db7a6f51028a35de72f35` | `0784deb94e2803745eda2947853bf0251c2bab9a048a557d19175b0530dd4342` |
| `docs/NEW_FRCMOD_CANDIDATES.md` | `e120b418916a79fa8059f673cf2a40910fc5dfe9eee84a307d5cfcb21110aa5f` | `9c3d8902001e2cf007f8e7349b8b700c651007ff604991dea02678c281de30f1` |
| `docs/PROTOCOL.md` | `054d72318759b8c5dc4739f1a18e2fd97fc724bbb08fa851a64c3c2760429fa5` | `01f6d475c47618d9967aa0eb6d2a0f30fe9b7e82fb614f02d0336e8976417163` |
| `docs/SQE_HF_RESP_PILOT_20261104.md` | `88cf671127c80cab7fad968eae968c0e8ef6156e6309bbc961f30b42906f83a4` | `33906c2bfcdcbdb61cbfc4d9720cfe25ec814bc783aa0b44e9207695fc2e5131` |
| `presets/charge_presets.json` | `bf1864e334b216f705bac29d9df44942d3b77c89c1caee1e5d0ee03a8b8bcb82` | `98c5177e2ccdae93476a64f29aeaa9f8bae84f3bee897484ad23bc79518299f2` |
| `references/reference_catalog.json` | `cc5fa291e8baef6c716b4bd5c7e046897ff5688e2dde95fa139b678eeccb128f` | `129f0279fce71e2089772730de774f8b857602416ea027bfa4f551ad16cb87f2` |
| `reports/CAMPAIGN_STATUS.json` | `fc941f75e4cce0e1018d995fc1ae35c55f11a8a923c428f339bf03e8da52a51c` | `816502908632db1d4bbd1ef982f7376b1b0cd88e933d67f6fe96479030067145` |
| `reports/FRCMOD_QM_EVIDENCE_20261105_attempt_001/EVIDENCE.md` | `1b60edd54df1a0e0fb61dc4db152ef6b4e440fe4a0b9f4838902c5b0ff3fbd07` | `343f7a4ee37a9d067a4378aee62e496d665072e9960a17e6e8a54a5f4c2335f7` |
| `reports/FRCMOD_QM_EVIDENCE_20261105_attempt_001/REPORT.html` | `1f0d97cb0528f4ee63011754eac463997740943db55d4bb01962b8754dd29b50` | `68da77e4f887131db6ffad44274128a1c50464ac15289a5a460fe1f3d2c2a672` |
| `reports/QM_SQE_UPDATE_20261104_attempt_001/CALIBRATION_COMPLETE.json` | `b428da850eff84f6bdd39b4259a59646b6e44a496bf67905c059355d286c701b` | `6f55dcf106818a1535718b550d70e0ef1f4c309321e971ab7f2400b28edd394e` |
| `reports/frcmod_audit.json` | `e19592dcf72221e9e79da9ea7d18446cad7ee3f261e859ef2bd5d29b9bfc95ec` | `615a51e0434d12c13746685028036ab8f4934664863c0cdb335262a38cfa5e3e` |
| `reports/modular_RESP_seven_model_diagnostic_pilot.json` | `10d45b38629441c2aef19e730b7be91b3cf3a3682b59724012719ef3f32a12c4` | `b82468d4b64a6fff90fd498d6a44df01289e76b0bfdc631a6b59bd42ee19bd5f` |
| `reports/modular_RESP_two_model_diagnostic_pilot.json` | `d93b7269d80f3eb51c465cd55280c0888ad528dc4aacc123afffa8998da75eae` | `6cb21160a6bb86f3059e6b4e19462e8265026311f5444b4d6dd022d5a3e6060c` |
| `reports/reference_charge_summary.csv` | `fc96e26c940c1c3874d76966dfbd22bd24df58087f47074129fb4480735a2e61` | `a910cbeb468597b879d9cc4c4ff11cfd8a5823c5d4aef5d58bb43917404ec9fb` |
| `reports/reference_charge_summary.json` | `9c5bbbdff5c2745596b948036109d50551cf255cb32833b6e60b4d2f596eac6f` | `dee603cd9f96c89765af6dcad27ba6991baa2e3b897e05268f18b1acde82a0d3` |
| `src/go_param/compare.py` | `27b0c0d6662a4f5e90d76890fc4a5f787d5b64cf6390239d9ac98425c1929673` | `48d5dbf347a2e1ebe744d60eb2125c8a26faee474a4e1ca257dde8842385b90f` |
| `src/go_param/frcmod_audit.py` | `6fada3a31403d4b8d2bb2c21ff6e8e2f8749e7819fdb72c1e74e1607613c27d3` | `fc97cf2a03904fe2b94a102ea66301dce98c9bad53d49ba479582a7e9a8eb075` |
| `src/go_param/modular.py` | `5eed6ca52083daff27efddfbf93f0b18ae1bad652f1203642bec1df0c58d7ea3` | `a6e5096388bb3d27238bb1190340d6cac1b23ec7d1d6709771cc53d24ab4861d` |
| `tests/test_frcmod_audit.py` | `3d981ea9df4c1915fe6fd77406ed86e58e60b54f34dbe46b745f71cc00847a37` | `5d75fbec44800ddd7707ec29afdeb931c99edd64dcbce9c931024905b72d8e12` |
