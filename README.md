# T&C source code

Source code of the Tethys-Chloris (T&C) land surface model, with the launchers
and case studies used by our group. It is based on the
[public T&C release](https://github.com/simonefatichi/TeC_Source_Code) by
Simone Fatichi (v1.5, July 2024).

T&C can be run in two ways:

| Launcher | What it runs |
|---|---|
| `Launcher_Dev_Distributed.m` | The whole catchment, on a grid |
| `Dev_Starter_MultiPoint.m` | One point, or several points of the catchment |

Both use the same site folder and the same configuration file.

## Contents

- [Getting started](#getting-started)
- [The working directory (site folder)](#the-working-directory-site-folder)
- [Version control](#version-control)
- [Work in progress](#work-in-progress)

## Getting started

1. **Clone the repository:**

   ```
   git clone https://github.com/CryoHydro/TeC_Source_Code.git
   ```

2. **Copy a case study** from `Case_study/` (e.g. `Case_study/Pasterze` or
   `Case_study/Shallap`) to a folder of your own, **outside the repository**.
3. **Check the configuration** of your copy, `Parameters/Site_Config_TC.m`: run
   period, name of the run (`Run_Folder`) and model options.
4. **Set `Site_Dir`** at the top of the launcher to the path of your copy.
5. **Run the launcher** in MATLAB.

## The working directory (site folder)

The code and the simulations are kept apart:

```
TeC_Source_Code/          the repository: code only, shared through GitHub
    Launcher_Dev_Distributed.m
    Dev_Starter_MultiPoint.m
    T&C_Code/  Functions/  Forcing/
    Case_study/           examples, to copy

TC_setups/                your own folder, anywhere outside the repository
    Pasterze/             site folder = Site_Dir
        Parameters/       configuration (Site_Config_TC.m) and parameter tables
        GeoData/          grids (dtm file)
        Forcing/          meteorological forcing
        Clusters/         table of points, <site_name>_POINTS.csv
        Outputs/          created by the launcher
```

**Why outside the repository?** Inputs and outputs are large and change with
every run. Inside the repository, git would list them as changes, and they could
easily be committed by mistake or cause conflicts when you update the code.

### Where to set it

In section 1 (`SITE SETUP`) of either launcher:

```matlab
Site_Dir = 'C:\path\to\TC_setups\Pasterze'; % Working directory (site folder)
```

This path is personal, so leave it out of your commits. To avoid editing the
launcher at all, you can type this in MATLAB before running it. It replaces the
`Site_Dir` written in the launcher until you close MATLAB:

```matlab
setenv('TC_SITE_DIR', 'C:\path\to\TC_setups\Pasterze')
```

On the HPC, set it in the job script
([example](Case_study/Kyzylsu/run_KYZ_OM_test.sh)):

```bash
export TC_SITE_DIR=/path/to/TC_setups/Pasterze
```

The folder can have any name (e.g. `Pasterze_250m`): the site name is read from
`CONFIG_vals.Site_name` in the configuration file.

### Where the outputs go

By default, to `<Site_Dir>/Outputs/Distributed/<Run_Folder>/` or
`<Site_Dir>/Outputs/PointScale/<Run_Folder>/`. To save them elsewhere, set
`CONFIG_vals.Output_Dir` in the configuration file, or `TC_OUTPUT_DIR` in the
job script.

### Notes on the case studies

- **Kyzylsu:** `REPO_Dir` and `Output_Dir` in `Site_Config_TC.m` are paths of
  another computer. Set both to `''` to use the defaults, or to your own paths.
- Your copy is not updated by `git pull`. If a case study changes in the
  repository, copy the new files yourself.

## Version control

### Branches

| Name | Use |
|---|---|
| `main` | Default branch, **the one to use** (formerly `TC_Dev`) |
| `old_workflow` | Former `master`: the benchmark workflow used from 2024. Kept, but no longer developed |
| `v1.0-benchmark` (tag) | Exact state of the benchmark workflow |

`main` is protected: nobody can push to it directly. Changes come in through
pull requests, approved by Cat (`CatFyffe`) or Achille (`achillejouberton`).

### Making a change

1. Start a new branch from an up-to-date `main`:

   ```
   git switch main
   git pull
   git switch -c my-change
   ```

2. Edit the code, then check what changed and commit only the files you want to share:

   ```
   git status
   git add Forcing/forcing_gridded.m
   git commit -m "Short description of the change"
   ```

3. Push the branch:

   ```
   git push -u origin my-change
   ```

4. On [GitHub](https://github.com/CryoHydro/TeC_Source_Code), click **Compare &
   pull request**, check that the base branch is `main`, describe the change and
   create the pull request. The reviewers are added automatically.
5. If changes are requested, commit and push them on the same branch: the pull
   request is updated.
6. Once it is merged, update your local `main`:

   ```
   git switch main
   git pull
   ```

### If you cloned the repository before the branches were renamed

The branches were renamed on GitHub, but not in your local copy. Run this once
(skip the lines of a branch you don't have locally):

```
git fetch origin --prune

git branch -m master old_workflow
git branch -u origin/old_workflow old_workflow

git branch -m TC_Dev main
git branch -u origin/main main

git remote set-head origin -a
```

`git branch -vv` should then show `main` following `origin/main`, and
`old_workflow` following `origin/old_workflow`.

## Work in progress

The multipoint launcher still needs some work:

- [ ] Gather the forcing parts into functions, as in the distributed launcher
- [ ] Add a small output manager
- [ ] Test that the distributed and multipoint launchers give roughly the same
      results, for at least one of the case studies
