---
venue: IROS
year: 2023
repo: meco-group__fatrop
url: https://github.com/meco-group/fatrop
commit: d16979a
paper: "FATROP: A Fast Constrained Optimal Control Problem Solver for Robot Trajectory Optimization and Control"
languages: C++, Python
ros: none
upstream_docker: Dockerfile works
replication_files: docker/Dockerfile.demo, docker/demo/run_demo.sh, docker/demo/bench_quadrotor.py
base_image: ubuntu:22.04 (via upstream Dockerfile)
gpu_required: "no"
data: none
demo: ctest unit tests, 13 C++ OCP/dense/graph examples, and the CasADi quadrotor point-to-point OCP solved with Ipopt (MUMPS) and Fatrop with timing
run_command: DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -t fatrop:upstream . && docker build -f docker/Dockerfile.demo --build-arg BASE_IMAGE=fatrop:upstream -t fatrop:demo . && docker run --rm fatrop:demo
result: partial
result_detail: "143/143 unit tests passed; 13/13 C++ examples converged; quadrotor p2p K=100: Ipopt-MUMPS 33 it 254 ms vs Fatrop 24 it 19.9 ms (12.8x), same objective 270.8378; paper's rockit benchmark suite and MA57/acados comparisons not in repo"
fixes: unittest googletest FetchContent fails on CMake 3.22 (DOWNLOAD_EXTRACT_TIMESTAMP read as URL), installed libgtest-dev in demo layer; upstream make -j$(nproc) limited to 3 jobs via legacy builder --cpuset-cpus 0-2
image_size: 1.72 GB (upstream layer 1.59 GB)
build_minutes: 12
work_minutes: 40
date: "2026-12-18"
---

## Summary

Fatrop is a structure-exploiting interior-point OCP solver (Riccati recursion with
stage-wise equality constraints, BLASFEO, Ipopt-style globalization). The upstream
`Dockerfile` (Ubuntu 22.04, BLASFEO, Fatrop from GitHub, CasADi 3.7.2 built with
Ipopt+MUMPS and the Fatrop plugin) builds and works unchanged. A demo layer
(`docker/Dockerfile.demo`) rebuilds Fatrop from the local checkout with tests and examples
and runs: all GoogleTest unit tests (143 passed), 13 C++ examples (all converged), and an
Ipopt-vs-Fatrop timing comparison on the repository's CasADi quadrotor point-to-point
example, where Fatrop reaches the same optimum 12.8x faster. This matches the paper's main
claim qualitatively (paper, quadrotor p2p: Fatrop 10.44 ms vs Ipopt-MA57 79.96 ms, 7.7x),
but the paper's benchmark suite itself (rockit models: cart-pendulum, hanging chain,
quadrotor obstacles, manipulator, truck with trailers) is not in this repository.

## Repository

- Shallow checkout at `d16979a` (2026-11-30); this is Fatrop 1.x, a rewrite of the 2023
  code that also adds dense and graph NLP interfaces and Lie-group variables.
- C++17 / CMake library, `unittest/` (GoogleTest), `examples/{ocp,dense,graph,casadi}`,
  `c_interface/`, `fatropgen/` (Python CasADi code generation), Sphinx docs.
- Upstream `Dockerfile` present (clones Fatrop from GitHub rather than using the local tree).

## Steps

1. Read README, CMake files, examples and the upstream Dockerfile. The paper's benchmarks
   (Tables III/IV) used rockit models with Ipopt+MA57 (HSL, licensed) and acados; none of
   that benchmark code is in the repository.
2. Built the upstream Dockerfile unchanged. It runs `make -j$(nproc)`; to respect the 3-job
   limit it was built with the legacy builder and a CPU set:
   `DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -t osrr/meco-group__fatrop:upstream .`
   (~10 min, mostly CasADi + Ipopt + MUMPS). Success; CasADi found Fatrop and built
   `casadi_nlpsol_fatrop`.
3. Ran `examples/casadi/quadrotor_example.py` in the upstream image (MPLBACKEND=Agg):
   Ipopt "EXIT: Optimal Solution Found." in 33 iterations (0.293 s), then Fatrop converged
   ("Solution found: True", total 18.3 ms).
4. Wrote `docker/Dockerfile.demo` (FROM the upstream image, rebuild from local source with
   `-DBUILD_TESTS=ON -DBUILD_EXAMPLES=ON`, `-j3`, non-root user `fatrop`). First build failed
   at configure:
   `CMake Error at .../ExternalProject.cmake:2806: At least one entry of URL is a path (invalid in a list)`
   from `unittest/CMakeLists.txt:23 (FetchContent_MakeAvailable)`: CMake 3.22 does not know
   `DOWNLOAD_EXTRACT_TIMESTAMP` (3.24+) and treats it as a URL. Fix: install `libgtest-dev`
   so `find_package(GTest)` succeeds and the fetch is skipped (no upstream file changed).
   Second build OK (~1 min); the CasADi codegen example was also generated and built.
5. Wrote `docker/demo/run_demo.sh` (ctest, 13 examples with exit-code checks, benchmark) and
   `docker/demo/bench_quadrotor.py` (runs the upstream quadrotor example unchanged via
   `runpy`, then re-solves the same Opti problem 10x with Ipopt and 10x with Fatrop, printing
   disabled, and compares iterations, median wall time and objective). Outputs go to a
   `mktemp -d` directory or `DEMO_OUT`.
6. Ran the demo with `--cpus=3 -e NVIDIA_VISIBLE_DEVICES=void`: PASS in 4.8 s. Spot-checked
   example logs (dense example matches closed form to 0; robot IK position/orientation error
   0; quadrotor Lie OCP converged in 13 iterations, terminal error 2.4 cm / 0.0275 rad).

## Result

```
100% tests passed, 0 tests failed out of 143
[bench] quadrotor p2p, K=100, 10 repeats (wall time incl. CasADi overhead)
[bench] solver        success     iter      objective    median ms
[bench] ipopt            True       33     270.837781       253.81
[bench] fatrop           True       24     270.837781        19.88
[bench] Fatrop speed-up over Ipopt(MUMPS): 12.8x; objective rel. diff 4.22e-11
[demo] ocp_impl_example                   ok  (23 ms)
[demo] ocp_impl_example_static            ok  (14 ms)
[demo] quadrotor_lie_example              ok  (15 ms)
[demo] quadrotor_mpc_example              ok  (115 ms)
[demo] quaternion_lie_multistep_example   ok  (2 ms)
[demo] mehrotra_qp_example                ok  (3 ms)
[demo] dense_example                      ok  (2 ms)
[demo] robot_ik_example                   ok  (2 ms)
[demo] pnp_lie_example                    ok  (2 ms)
[demo] quaternion_lie_example             ok  (2 ms)
[demo] graph_example                      ok  (2 ms)
[demo] graph_slam_example                 ok  (194 ms)
[demo] ocp_impl_example_codegen           ok  (5 ms)
[demo] casadi quadrotor benchmark: ok
[demo] RESULT: PASS
```

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/meco-group__fatrop.git
cd meco-group__fatrop
DOCKER_BUILDKIT=0 docker build --cpuset-cpus 0-2 -t fatrop:upstream .   # or plain docker build
docker build -f docker/Dockerfile.demo --build-arg BASE_IMAGE=fatrop:upstream -t fatrop:demo .
docker run --rm fatrop:demo
# options: -e DEMO_REPEATS=N  -e DEMO_SKIP_TESTS=1  -e DEMO_OUT=/out -v <dir>:/out
```

## Limitations / notes

- Paper vs repo: the paper's benchmark (10 rockit problems; Ipopt with MA57; acados SQP with
  HPIPM for the MPC problems) is not included in the repository. MA57 (HSL licence) was not
  used; Ipopt ran with the free MUMPS solver, which is slower than MA57, so the 12.8x
  speed-up is not directly comparable to the paper's 7.7x on its quadrotor p2p problem
  (different model and K as well). acados comparisons were skipped (not in repo).
- Timings include CasADi call overhead and were measured on a shared host with `--cpus=3`;
  BLASFEO was built with `TARGET=X64_AUTOMATIC` by the upstream Dockerfile.
- The upstream Dockerfile clones Fatrop and BLASFEO `master` from GitHub (unpinned); the demo
  layer replaces Fatrop with the local checkout, so the CasADi plugin links the local build.
- Build parallelism: upstream image built with `--cpuset-cpus 0-2` (nproc = 3), demo layer
  with `-j3`; all containers run with `--cpus=3`. No GPU, no ROS.
- Local image tags used: `osrr/meco-group__fatrop:upstream`, `osrr/meco-group__fatrop:demo`.

## Reviewer note (2026-12-18)

Downgraded from success to partial. The paper's benchmark (10 rockit problems, Tables III/IV, with Ipopt+MA57 and acados) is not in the repo, so none of the paper's numbers were reproduced. The 12.8x speed-up is on the repo's own quadrotor example, with Ipopt using MUMPS, and is not comparable to the paper's 7.7x. Fatrop itself works: all unit tests and examples pass.

Checked in the source and logs:
- unittest/CMakeLists.txt:21 uses `DOWNLOAD_EXTRACT_TIMESTAMP TRUE`, a FetchContent option added in CMake 3.24, while Ubuntu 22.04 ships 3.22. This justifies the system-GTest workaround.
- The upstream Dockerfile uses `make -j$(nproc)` at lines 21, 30 and 44, so it was built with `--cpuset-cpus 0-2`.
- demo_run.log shows the 13 examples ok, the CasADi quadrotor benchmark ok and `[demo] RESULT: PASS`.
- Only untracked files were added to the repo.

## Build check on upstream HEAD (2026-12-18)

The replication above used commit `d16979a`. Before this PR, the demo layer was rebuilt from
upstream `main` at `f30c928` (the upstream image's own clone was already at that commit) and
run with `--cpus=3`: `[demo] RESULT: PASS`, 145/145 unit tests, 13/13 examples, quadrotor p2p
Ipopt-MUMPS 33 it 292.8 ms vs Fatrop 24 it 21.5 ms (13.6x), same objective 270.837781.
