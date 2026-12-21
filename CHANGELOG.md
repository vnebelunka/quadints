# Changelog
All notable changes to this project will be documented in this file. See [conventional commits](https://www.conventionalcommits.org/) for commit guidelines.

- - -
## [v0.3.0](https://github.com/vnebelunka/quadints/compare/e18b71763dc7cc5a9c9ea51a2bcd8d02f1962383..v0.3.0) - 2026-12-21
#### Features
- (**domain**) generalize segmen+triangle into simplex concept - ([005c67e](https://github.com/vnebelunka/quadints/commit/005c67e40e651d69ec0c29e822fb52817194d014)) - Mass Ilya
- (**domain**) generalize bar_coords and bad_dirs - ([88a74dc](https://github.com/vnebelunka/quadints/commit/88a74dc16761b6f9e768ca852745278f17a26791)) - Mass Ilya
#### Bug Fixes
- (**comptime**) update 1d comptime maxlevel (for clang) - ([bd4372a](https://github.com/vnebelunka/quadints/commit/bd4372a46f359f4298f715b6a8c667483d724a7c)) - Mass Ilya
- (**domain**) fix bar assert: epsilon -> epsilon() - ([a07adcd](https://github.com/vnebelunka/quadints/commit/a07adcd0c8141ee254fa4c4a1e6213c83a62319b)) - Mass Ilya
#### Documentation
- (**examples**) add checks if user's class define simplex triangle - ([3981f0c](https://github.com/vnebelunka/quadints/commit/3981f0c4e4cd6b8db7bd2719808fe5f36d5c6d5a)) - Mass Ilya
- add comments to to_domain funcs - ([82a715d](https://github.com/vnebelunka/quadints/commit/82a715df018a572a7593e5bacb8b7dbb3cd90835)) - Mass Ilya
#### Tests
- (**domain**) add concept tests for segment and triangle - ([45ac47a](https://github.com/vnebelunka/quadints/commit/45ac47a4d1fbf43cb07923d4738fa0a88b357f41)) - Mass Ilya
- (**domain**) add tests for new bar coords (constuctors, invarinats and arithmetic) - ([d6772a9](https://github.com/vnebelunka/quadints/commit/d6772a9ab9bad75f20e5888a3649809a37b62247)) - Mass Ilya
#### Refactoring
- (**domain**) rename concepts: add "is_[something]" - ([6831e7e](https://github.com/vnebelunka/quadints/commit/6831e7e1b3d397e099e929ca8036191d269ab7fd)) - Mass Ilya
- split simplex into declaration and to_domain funcs. Rename common/to_domain into get_domain_points interface - ([61e1806](https://github.com/vnebelunka/quadints/commit/61e18065d11ab647f122b1e9c35e6cda908249e9)) - Mass Ilya

- - -

## [v0.2.0](https://github.com/vnebelunka/quadints/compare/1c5d887973fa14a9e28a5eda0eafd68e69f68f82..v0.2.0) - 2026-12-19
#### Features
- (**SoA**) add SoA interface for 2d integrate_collect - ([4fb6a3d](https://github.com/vnebelunka/quadints/commit/4fb6a3d13e1e0710f9567e80605f46fc68b31546)) - Mass Ilya
- (**SoA**) add SoA interface for 1d integrator (static) - ([83ea3a5](https://github.com/vnebelunka/quadints/commit/83ea3a53d784adaca29e692d97e7308b22d16196)) - Mass Ilya
- (**SoA**) impliment to_domain_SoA for triangle/segment bar coords - ([42652ab](https://github.com/vnebelunka/quadints/commit/42652abc30575139d9033cced1ffeccedfec5c32)) - Mass Ilya
- (**SoA**) add to_domain_SoA interface - ([df85031](https://github.com/vnebelunka/quadints/commit/df8503156535fc2d536a40a67b13ff8c4f2a7ad4)) - Mass Ilya
- (**SoA**) add SoA points: trait, concept and interface - ([4021e79](https://github.com/vnebelunka/quadints/commit/4021e7963da568e90f8ed1d7669755dab817901a)) - Mass Ilya
#### Tests
- (**SoA**) add 2d Tests for integrate collect - ([d6fad08](https://github.com/vnebelunka/quadints/commit/d6fad0853a39d19f82aaf22f973a1846b52b6ed4)) - Mass Ilya
- (**SoA**) add tests for 1d integrator with SoA interface - ([965d905](https://github.com/vnebelunka/quadints/commit/965d9059c35feb05e33a8a4aa1f1b9ba2a087e74)) - Mass Ilya
- (**SoA**) test to_domain_SoA - ([530c2bf](https://github.com/vnebelunka/quadints/commit/530c2bfcfffc180538e6eb6e5af961963bcc0dea)) - Mass Ilya
- (**SoA**) add tests for SoA interface - ([2dae036](https://github.com/vnebelunka/quadints/commit/2dae0368915e737b0977822d3066ffe4449dd4f2)) - Mass Ilya
- (**examples**) add soa examples - ([d9ddf51](https://github.com/vnebelunka/quadints/commit/d9ddf518e84f7f27dfdce2b85d7834f60655aa2d)) - Mass Ilya
- (**fix**) fix EXPECT tol for mixed quad - ([01f10b1](https://github.com/vnebelunka/quadints/commit/01f10b1e242b61615584629615354d4b85aecb0b)) - Mass Ilya
- (**fix**) up Rtol for mixed quad for possible stack overflow on Windows - ([1c5d887](https://github.com/vnebelunka/quadints/commit/1c5d887973fa14a9e28a5eda0eafd68e69f68f82)) - Mass Ilya
#### Style
- move headers to /include/quadints instead of quadints - ([d5f16fa](https://github.com/vnebelunka/quadints/commit/d5f16fa2d5604575fd0d490760b0d7fa8e31ce85)) - Mass Ilya

- - -

## [v0.1.1](https://github.com/vnebelunka/quadints/compare/67e46c1476f26cfd50962a7e9cbce2f111fff11d..v0.1.1) - 2026-12-06
#### Bug Fixes
- (**adaptive**) use strict max_level bound in 2d integrators - ([b520feb](https://github.com/vnebelunka/quadints/commit/b520febdbe97c000029a0c67c37f23a94d97890f)) - Mass Ilya
- (**common**) use abs instead of norm in magnitude - ([ed52883](https://github.com/vnebelunka/quadints/commit/ed528834cd0bb31ce78af5d53129da1c7f42ecb0)) - Mass Ilya
- (**integrate**) validate runtime quadrature buffer size - ([3e29076](https://github.com/vnebelunka/quadints/commit/3e29076698d30ae1b4081de9ab6b5636b552f914)) - Mass Ilya
#### Tests
- (**adaptive**) split 2d adaptive tests into exact, convergence and mixed suites - ([2c5843e](https://github.com/vnebelunka/quadints/commit/2c5843ed791aeb9ba8ad9a25c8f12e9d1cb1b44e)) - Mass Ilya
- (**adaptive**) update 1d convergence fixtures - ([67846a8](https://github.com/vnebelunka/quadints/commit/67846a85c3f7c21c1069f5783d91a10c0a2ffd88)) - Mass Ilya
- (**adaptive**) add exactness and convergence tests - ([4804515](https://github.com/vnebelunka/quadints/commit/4804515f9960e4a4a595fec885bd4d56135399fa)) - Mass Ilya
- (**cmake**) split test tree into labelled suites - ([ca19ae1](https://github.com/vnebelunka/quadints/commit/ca19ae180f88a3a285bf5265cbe37ee921201c80)) - Mass Ilya
- (**fix**) fix debug/release mode different paths for small buf - ([799a582](https://github.com/vnebelunka/quadints/commit/799a582bc737c38b24f7c3cbec8c782fd0943a69)) - Mass Ilya
- (**fix**) add collect_alligned to test set - ([e3c2e56](https://github.com/vnebelunka/quadints/commit/e3c2e56f767b7d455d7e1f174d6f0d3fb20e899e)) - Mass Ilya
- (**simd**) split aligned batch tests into 1d and 2d - ([c5ac4bd](https://github.com/vnebelunka/quadints/commit/c5ac4bdab256cbfbd1d02160b16c0bd34d42165d)) - Mass Ilya
#### Build system
- (**cmake**) fix lto_flag - ([67e46c1](https://github.com/vnebelunka/quadints/commit/67e46c1476f26cfd50962a7e9cbce2f111fff11d)) - Mass Ilya
#### Miscellaneous Chores
- (**gitignore**) ignore Zed editor files - ([b2d6323](https://github.com/vnebelunka/quadints/commit/b2d6323d838a8fb9d2da6e067835933f56d9eac8)) - Mass Ilya
- (**test**) add clang-tidy configuration - ([2060a36](https://github.com/vnebelunka/quadints/commit/2060a367d5a527767025f540cb6422afa230e480)) - Mass Ilya

- - -

## [v0.1.0](https://github.com/vnebelunka/quadints/compare/ef21eba33df25d0b04f093a639f64b4a725bebdb..v0.1.0) - 2026-12-02
#### Features
- (**adadptive**) add callback function for adaptive integration - ([258c0b8](https://github.com/vnebelunka/quadints/commit/258c0b809dabe537809bd04b21d4faa57e275e47)) - Mass Ilya
- (**adaptive_integrator**) add Custom stop criterion for adaptive integration - ([13bb6d8](https://github.com/vnebelunka/quadints/commit/13bb6d83117a3c3f0660b2fd9e587b848bce5372)) - Mass Ilya
- (**addaptive_integration**) add adaptive integration class and func - ([1d2d1eb](https://github.com/vnebelunka/quadints/commit/1d2d1eb1895ebbb1da9af06ff410d5d0a3413987)) - Mass Ilya
- (**dynamic_quad**) add new interface for integrate_collect2 - ([6429abd](https://github.com/vnebelunka/quadints/commit/6429abd04f5c15780d942abbe1099cb4b97018af)) - massia
- (**dynamic_quad**) add implimentation for double integrals - ([3bfae4f](https://github.com/vnebelunka/quadints/commit/3bfae4f07962f45351d1cc4c148de03ba7ed05e6)) - Mass Ilya
- (**integrate**) add versions for aligned arrays into integration. Update linalg to work with aligned_array - ([9bd5e75](https://github.com/vnebelunka/quadints/commit/9bd5e753f2025a89ecba0b0d1eed6ac82e954194)) - Mass Ilya
- (**integrators**) add buffer arg for dynamic quad - ([d07e93f](https://github.com/vnebelunka/quadints/commit/d07e93f5549629fe721b5910915486fc62a481a6)) - massia
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) (**interface**) triangle quads now accepts vertrices as a method - ([92cc550](https://github.com/vnebelunka/quadints/commit/92cc5508ef8111e0cf0573a4103642f34478982d)) - Mass Ilya
- (**interface**) and double integral function - ([8b2e219](https://github.com/vnebelunka/quadints/commit/8b2e2194de8c431b9cbe51801920828b8b411ed3)) - Mass Ilya
- (**linalg**) add dot_product and quad_form evaluation with avx512 intrisic versions - ([4113d8e](https://github.com/vnebelunka/quadints/commit/4113d8ecd3435e3cad7e4e63128c0ceab3efc08f)) - Mass Ilya
- (**quadrature_eval**) add overload of quadratic_form for ReturnType=complex<double> - ([0ab08e0](https://github.com/vnebelunka/quadints/commit/0ab08e0a10daa18e42ad9ad2dbff9ba2eccb0d7e)) - Mass Ilya
- (**quadratures**) collected quadrature now returns aligned array - ([6a7d7ad](https://github.com/vnebelunka/quadints/commit/6a7d7ad0ec7fd535dbfdf3c11c26d26c376534a4)) - Mass Ilya
- (**spillter**) add splitter with dynamic depth arg - ([2d99236](https://github.com/vnebelunka/quadints/commit/2d99236ece3223f6a59e79ffcdc89590d65635f5)) - massia
- (**splitter**) add triangle splitter - ([95aff06](https://github.com/vnebelunka/quadints/commit/95aff06631b2c4793fe100fa1e513daff5e39580)) - Mass Ilya
- (**triangle-quadratures**) update 7point formula - ([44a5b65](https://github.com/vnebelunka/quadints/commit/44a5b6543bc37c0ba8e08727cc5382cb6a3548e7)) - Mass Ilya
- introduce align_array for aligned insts - ([3693f29](https://github.com/vnebelunka/quadints/commit/3693f290682cb0d9f63103fa00050917bb965d86)) - Mass Ilya
- add dynamic quadrature functionality - ([4c0655a](https://github.com/vnebelunka/quadints/commit/4c0655ae26dfc80f86fca0d794cee18cbe3a7ee9)) - Mass Ilya
#### Bug Fixes
- (**2d-integration**) 2d integral now works correct - ([c804f55](https://github.com/vnebelunka/quadints/commit/c804f55c9f1d585b2e9f8bdff41aa2361afbccea)) - Mass Ilya
- (**basic_integrator**) add static check for size of func_arr on stack - ([077872d](https://github.com/vnebelunka/quadints/commit/077872d41a3dc842a52c4f71d338b5fc6fa99210)) - Mass Ilya
- (**benches**) correct dynamic brench - ([3022ca6](https://github.com/vnebelunka/quadints/commit/3022ca6bcbf630f26d62092a944b4991217fb526)) - Mass Ilya
- (**clang-build**) change some constexpr thing for clang constevl limit - ([4f18afd](https://github.com/vnebelunka/quadints/commit/4f18afdc06f491ab87056006f4f7878be87c8326)) - Mass Ilya
- (**concepts**) fix batch concept for N != M - ([b650215](https://github.com/vnebelunka/quadints/commit/b650215c5e4231cfbb41f53c4653ead7904830c5)) - massia
- (**criterion**) fix error func for default criterion - ([2181f6a](https://github.com/vnebelunka/quadints/commit/2181f6ab7c8364c44c391a23f17edc93067039ec)) - Mass Ilya
- (**crosscompile**) fix M_PI for mvcc - ([4eb86df](https://github.com/vnebelunka/quadints/commit/4eb86dfa6fa5eca5a8afdaac40ea5d9380fe085a)) - Mass Ilya
- (**crosscompile**) fix triangle concept and constexpr mes - ([c2b873f](https://github.com/vnebelunka/quadints/commit/c2b873f0d14497c3bcb5de54e311ba46d120e293)) - Mass Ilya
- (**crosscompile**) fix triangle concept and constexpr mes - ([f6b4e60](https://github.com/vnebelunka/quadints/commit/f6b4e60d35baa9a13af8fcd66c1a597ea8201a37)) - Mass Ilya
- (**dynyamic_quad**) points and weights now evaluates once - ([0ba850c](https://github.com/vnebelunka/quadints/commit/0ba850c0a879d376daeb3b81e9a07449aa084623)) - Mass Ilya
- (**linalg**) fix unitialized res in dot_product - ([e3280e9](https://github.com/vnebelunka/quadints/commit/e3280e9c6a99de209544f525ad45743308856ce1)) - Mass Ilya
- (**quad_form**) call fallback from correct namespace - ([90219f9](https://github.com/vnebelunka/quadints/commit/90219f929fd495c7fa477c71729093fd4c209a82)) - Mass Ilya
- (**tests**) add test utility.hpp - ([93da2c2](https://github.com/vnebelunka/quadints/commit/93da2c2f6e878d9905f4a8bb298d743683edab9b)) - Mass Ilya
#### Tests
- (**adaptive_integrator**) update tests to custom integrator - ([b869374](https://github.com/vnebelunka/quadints/commit/b8693745e531dcd107eae0880b102e7f76ab4364)) - Mass Ilya
- (**adaptive_integrator**) add initial tests for adaptive integrator - ([ac9352e](https://github.com/vnebelunka/quadints/commit/ac9352e285b060c532c27e4ad83f841c3835e5f5)) - Mass Ilya
- (**avx512**) add test for aligned array, and vectorized cos - ([41b8831](https://github.com/vnebelunka/quadints/commit/41b88317ed87cd352a60c5753c8b0a6dda867031)) - Mass Ilya
- (**bench**) change to static quads - ([769c012](https://github.com/vnebelunka/quadints/commit/769c0127df14b5fd56d35ebff83efce6f6c7a09c)) - Mass Ilya
- (**bench**) change to collect version of integral - ([1438dc2](https://github.com/vnebelunka/quadints/commit/1438dc299f4bd450ce331519b73a671caf27739d)) - Mass Ilya
- (**bench**) remove constant func from benchmarking - ([9b9dd85](https://github.com/vnebelunka/quadints/commit/9b9dd859fbf1a20cd33c22fc438f114511e4d37a)) - Mass Ilya
- (**benches**) refactor benches cmake and fix warnings for unused args in const func - ([acf9692](https://github.com/vnebelunka/quadints/commit/acf96927a0d645a86c1f3088be3c30c67b751719)) - Mass Ilya
- (**benches**) add clober to main bench - ([a0ecfb5](https://github.com/vnebelunka/quadints/commit/a0ecfb5892be4f71caedc47e95bf82c892559469)) - Mass Ilya
- (**benches**) add bench for double triangle (still naive version) - ([f9c656f](https://github.com/vnebelunka/quadints/commit/f9c656f072e745ef3aa8c8e2965a448193c25e1b)) - Mass Ilya
- (**benches**) benching most naive implimentation of 1d quad - ([6dbddc1](https://github.com/vnebelunka/quadints/commit/6dbddc1642a544f6ba634c6d5341a21d486dbd75)) - Mass Ilya
- (**benches**) add benches for 2d dynamic quadrature - ([e192c68](https://github.com/vnebelunka/quadints/commit/e192c68bd889df777b57207b0e844af05a64915e)) - Mass Ilya
- (**benches**) add custom metrix to benchmarks - ([ec6e68f](https://github.com/vnebelunka/quadints/commit/ec6e68f01eee170eff2fbd507f9646e4f7ba0f91)) - Mass Ilya
- (**benches**) add benchmarks for 1 and 2 triangles.cpp - ([f19a09e](https://github.com/vnebelunka/quadints/commit/f19a09e2f8876a3b219f7bf6a03ea1307fcd0a36)) - Mass Ilya
- (**benches**) add benchmarks for adaptive triangle integration - ([ee0c2b6](https://github.com/vnebelunka/quadints/commit/ee0c2b6a8f59737b344cb9de783eb9aa39ae5f84)) - Mass Ilya
- (**buffer**) add test and bench for dynamic integrator with buffer - ([29944e4](https://github.com/vnebelunka/quadints/commit/29944e4a9cb080535a03469daf7e684842d70726)) - massia
- (**cmake**) refactor test/cmake - ([57222f1](https://github.com/vnebelunka/quadints/commit/57222f1ea881a1a1e5fa56bb246920a3597833e1)) - Mass Ilya
- (**dynamic_quad**) update tests for dynamic quad according to new interface - ([5fe712b](https://github.com/vnebelunka/quadints/commit/5fe712b7305d277386e50edc47c28bacdf5b6dfd)) - Mass Ilya
- (**dynamic_quad**) add tests for dynamic quads and change existing one for adaptive integration - ([5cbb258](https://github.com/vnebelunka/quadints/commit/5cbb258a275613af27465f536894cced4d30efbf)) - Mass Ilya
- (**dynamic_quad**) add test and bench for dynamic quadrature - ([fd47630](https://github.com/vnebelunka/quadints/commit/fd476307478ee53a66d04876f2d862a621165681)) - Mass Ilya
- (**splitter**) add simple split test with 0 depth - ([e7ae085](https://github.com/vnebelunka/quadints/commit/e7ae0859f2d04a5625a4333b64a480b00072d8e0)) - Mass Ilya
- (**utility**) add operator- for test point2d - ([e8b24ba](https://github.com/vnebelunka/quadints/commit/e8b24bac6acc9a5884e0036a4267e02a54e807f1)) - Mass Ilya
- fix warnings of reorder in splittriangle - ([e2d03bf](https://github.com/vnebelunka/quadints/commit/e2d03bf5b24594a0a536426ad92a7a837004357e)) - Mass Ilya
#### Build system
- (**Cmake**) fix CMakeLists.txt - ([e5bee36](https://github.com/vnebelunka/quadints/commit/e5bee369fddf4719c29b2c08d1243d6d7c327cdb)) - Mass Ilya
- (**benchmark**) gbench activates with options - ([826c567](https://github.com/vnebelunka/quadints/commit/826c5676d40d03412b8a4752d6747aeac8d9e1c6)) - massia
- (**cmake**) add versioning and installation rules - ([f1f4227](https://github.com/vnebelunka/quadints/commit/f1f422719bf1cef835ded89a20069d79f0147251)) - Mass Ilya
- (**cmake**) forget to add cmake/detectavx512 file - ([a552522](https://github.com/vnebelunka/quadints/commit/a55252255f305e19e55d9d5807c7ab540e3855a7)) - Mass Ilya
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) (**cmake**) refactor root cmake - ([37daf23](https://github.com/vnebelunka/quadints/commit/37daf23279fe7457efe9eea742337990a80c64a5)) - Mass Ilya
- (**cmake**) remove uneccasary avx-512 definition - ([9caf5c9](https://github.com/vnebelunka/quadints/commit/9caf5c96b54c55e1ba682962918c1ed769da0ae9)) - Mass Ilya
- (**cmake**) move cxx standard to lib definition - ([2588942](https://github.com/vnebelunka/quadints/commit/25889424ed0b250ab45b263dc46c4f8fd3c1bab7)) - Mass Ilya
- (**deps**) change sleef to be unecessary dep - ([b24df9a](https://github.com/vnebelunka/quadints/commit/b24df9aecf58f423f99a6df68c296615677c6108)) - Mass Ilya
- (**options**) disable benchmarking by default - ([1ddd815](https://github.com/vnebelunka/quadints/commit/1ddd815b26f8b64827c20865b8500e2d57113269)) - Mass Ilya
#### Refactoring
- (**adaptive**) simplify return types for integrators - ([8858096](https://github.com/vnebelunka/quadints/commit/8858096143afea7166eb03b78c7aa924292c4918)) - Mass Ilya
- (**addaptive_integrator**) deduce Scalar type of Integrator and add concept checks for it - ([7c41fce](https://github.com/vnebelunka/quadints/commit/7c41fced3bdf9c783ff7c0b0e3a7d455f32b3f9e)) - Mass Ilya
- (**concepts**) refactor quadrule concept - ([3bf5859](https://github.com/vnebelunka/quadints/commit/3bf5859749b1b1e9a0bd8db2a8f713c90e35610d)) - Mass Ilya
- (**dynamic_quad**) better interface for dynamic quad integrators (single) - ([f3a8c03](https://github.com/vnebelunka/quadints/commit/f3a8c03a99e5d983f92bb9adef05cec0f0ec6acc)) - Mass Ilya
- (**includes**) remove include dir - ([58e5492](https://github.com/vnebelunka/quadints/commit/58e54926e0d621989302a68e10c03b5c2ad23d0d)) - Mass Ilya
- (**interace**) create quadints namespace - ([f24dc29](https://github.com/vnebelunka/quadints/commit/f24dc29e5a2cfee373878333e675dca33cc8b470)) - Mass Ilya
- ![BREAKING](https://img.shields.io/badge/BREAKING-red) (**quadints**) put quadint headers in subdirs - ([53429cd](https://github.com/vnebelunka/quadints/commit/53429cd608ad5cc132cd89b96457ab76b4ba6a76)) - massia
#### Miscellaneous Chores
- (**commits**) and another try - ([0ac8035](https://github.com/vnebelunka/quadints/commit/0ac803517eca5168bc5d0bb265d3a518ffe77549)) - massia
- (**commits**) trying to fix pre-commit - ([8e23a0d](https://github.com/vnebelunka/quadints/commit/8e23a0d34dacd1b8304690d34fdf9eca9fce856b)) - massia
- (**commits**) update koji precommit - ([862b483](https://github.com/vnebelunka/quadints/commit/862b483d4438f7a851d91ae584b044a58c4f2186)) - massia
- (**commits**) add koji to pre-commit - ([ddc2f2e](https://github.com/vnebelunka/quadints/commit/ddc2f2ed1e22ddcd09fcee22f08505bff84f1c7b)) - massia
- (**git**) add shared git hooks - ([a74d611](https://github.com/vnebelunka/quadints/commit/a74d61128dd581ecf6f0c6eec1dabd1e5a899b02)) - massia
- (**gitignore**) add all builds and compile_commands to .gitignore - ([8ab4607](https://github.com/vnebelunka/quadints/commit/8ab4607c0423dc410a0634a6a275f9ee2fde6d38)) - Mass Ilya
- (**pre-commit**) run build with existing builddir only on pre-commit stage - ([5bad006](https://github.com/vnebelunka/quadints/commit/5bad006ff8b95e00e64577e136308a4166c3eb63)) - Mass Ilya
- (**pre-commit**) build&test existing build dir on pre-commit - ([2f428b4](https://github.com/vnebelunka/quadints/commit/2f428b4f7881dcdbec1a42ab047600276e84dc13)) - Mass Ilya
- (**pre-commit**) run build&test in tmp build - ([7e3b4bf](https://github.com/vnebelunka/quadints/commit/7e3b4bfbdee6f5813da94c84667cb7f468192e21)) - Mass Ilya
- (**pre-commit**) don't use koji for merges - ([823b477](https://github.com/vnebelunka/quadints/commit/823b4771e30e31d1eaded45e209125134544d084)) - Mass Ilya
- (**pre-commit**) add koji as commit message formatter - ([45af7f1](https://github.com/vnebelunka/quadints/commit/45af7f10e8131bcdcf5c9aae7b9771bbb94254de)) - Mass Ilya
- (**pre-commit**) add .pre-commit checks - ([4cc7d65](https://github.com/vnebelunka/quadints/commit/4cc7d65ee19874782fa30d20edce8b7f300f7487)) - Mass Ilya
#### Style
- (**format**) format CMakeList.txt - ([cee4e04](https://github.com/vnebelunka/quadints/commit/cee4e04cc8e757a5e3e9401fbfcaf953d0747e03)) - Mass Ilya
- (**format**) format quadints headers - ([6982c81](https://github.com/vnebelunka/quadints/commit/6982c81171b87c6cdb87c41d5f724f79a20ac56c)) - Mass Ilya
- (**format**) format with .clangd - ([18b6b1e](https://github.com/vnebelunka/quadints/commit/18b6b1ee5d23062a4852de93d54dd964a49cbab1)) - Mass Ilya
- (**formatting**) format according to .clang-format - ([d4d06aa](https://github.com/vnebelunka/quadints/commit/d4d06aa37cfeff72d1275b1c9ccfb4fc7c627417)) - massia
- formatting StopCriterion - ([a41c879](https://github.com/vnebelunka/quadints/commit/a41c8793247ce65ed63c766646052fae9824ed57)) - Mass Ilya

- - -

Changelog generated by [cocogitto](https://github.com/cocogitto/cocogitto).