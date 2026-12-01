# Running MOOSE using containers

It is easiest for users to run MOOSE through a containerized release of the
simulation software. Containers are lightweight software packages that contain
all the dependencies required to execute the contained software application.
MOOSE periodically publishes a containerized package containing the latest
changes [here](https://github.com/orgs/idaholab/packages?repo_name=moose).

The MOOSE container can lag behind the latest changes by several months at
times so it is often better to use the latest Canary container release as this
should be compatible with the most up to date UKAEA examples. This is the
container the rest of this tutorial will be build around and can be found
[here](https://github.com/aurora-multiphysics/canary/pkgs/container/canary-moose-dev).

## Installing Canary container

Provided you have docker engine installed it should be as simple as creating a
[personal access token](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/managing-your-personal-access-tokens)
on your GitHub account with `read:packages` permissions, and then
running:

```sh
docker login ghcr.io -u YOUR_GITHUB_USERNAME
docker pull ghcr.io/aurora-multiphysics/canary-moose:LATEST_VERSION
```

Just ensure that the latest release used is the one marked `next` and not a
`buildcache` version as this will not work.

## Using the container

To run a MOOSE simulation using this container head to the root directory of
your MOOSE or canary install and run

```sh
docker run --rm -it \
    -v "$PWD:/work" -w /work \
    --entrypoint /bin/bash \
    ghcr.io/aurora-multiphysics/canary-moose:INSTALLED_VERSION
```

This will activate the container with access to the directory it is in. This
state can be exited via `Ctrl+D`. The `moose_test-opt` executable used to run
MOOSE input files can be found in `/opt/moose/bin/moose_test-opt`. To run an
input file simply run the following:

```sh
cd TEST_DIRECTORY
/opt/moose/bin/moose_test-opt -i TEST_INPUT_FILE.i
```
