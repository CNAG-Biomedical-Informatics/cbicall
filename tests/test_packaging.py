import json
import sys
from types import SimpleNamespace

import pytest
import yaml

from cbicall import __main__ as main_mod
from cbicall import __version__
from cbicall import demo
from cbicall import paths
from cbicall import resource_install


def _runtime_tree(root):
    registry = root / "workflows" / "registry" / "cbicall-workflow-registry.yaml"
    catalog = root / "resources" / "cbicall-resource-catalog.json"
    registry.parent.mkdir(parents=True)
    catalog.parent.mkdir(parents=True)
    registry.write_text("workflows: {}\n", encoding="utf-8")
    catalog.write_text("{}\n", encoding="utf-8")
    return root


def test_runtime_paths_support_override_installed_and_source_layouts(tmp_path, monkeypatch):
    override = _runtime_tree(tmp_path / "override")
    monkeypatch.setenv("CBICALL_ROOT", str(override))
    assert paths.runtime_root() == override.resolve()

    monkeypatch.setenv("CBICALL_ROOT", str(tmp_path / "invalid"))
    with pytest.raises(RuntimeError, match="CBICALL_ROOT"):
        paths.runtime_root()

    monkeypatch.delenv("CBICALL_ROOT")
    package_dir = tmp_path / "site" / "cbicall"
    installed = _runtime_tree(package_dir / "_runtime")
    monkeypatch.setattr(paths, "__file__", str(package_dir / "paths.py"))
    assert paths.runtime_root() == installed

    source = tmp_path / "checkout"
    (source / "workflows").mkdir(parents=True)
    module_file = source / "src" / "cbicall" / "config.py"
    module_file.parent.mkdir(parents=True)
    monkeypatch.setattr(paths, "__file__", str(tmp_path / "package-without-runtime" / "paths.py"))
    assert paths.runtime_root(str(module_file)) == source


def test_runtime_paths_report_missing_assets_and_build_explicit_paths(tmp_path, monkeypatch):
    monkeypatch.delenv("CBICALL_ROOT", raising=False)
    monkeypatch.setattr(paths, "__file__", str(tmp_path / "empty" / "src" / "cbicall" / "paths.py"))
    with pytest.raises(RuntimeError, match="runtime assets were not found"):
        paths.runtime_root()

    root = tmp_path / "root"
    assert paths.workflow_registry_path(root).name == "cbicall-workflow-registry.yaml"
    assert paths.workflow_registry_schema_path(root).name.endswith("schema.json")
    assert paths.resource_catalog_path(root).name == "cbicall-resource-catalog.json"
    assert paths.resource_catalog_schema_path(root).name.endswith("schema.json")
    assert paths.resource_installer_path(root) == root / "scripts" / "download_cbicall_bundle.py"


def test_console_main_returns_codes_and_preserves_debug_tracebacks(monkeypatch, capsys):
    monkeypatch.setattr(main_mod, "_line_buffer_standard_streams", lambda: None)
    monkeypatch.setattr(main_mod, "main", lambda: 7)
    assert main_mod.console_main() == 7

    def interrupted():
        raise KeyboardInterrupt

    monkeypatch.setattr(main_mod, "main", interrupted)
    assert main_mod.console_main() == 130
    assert "Interrupted by user" in capsys.readouterr().err

    def failed():
        raise ValueError("bad input")

    monkeypatch.setattr(main_mod, "main", failed)
    monkeypatch.setattr(sys, "argv", ["cbicall"])
    assert main_mod.console_main() == 1
    assert "ERROR: bad input" in capsys.readouterr().err

    monkeypatch.setattr(sys, "argv", ["cbicall", "run", "--debug"])
    with pytest.raises(ValueError, match="bad input"):
        main_mod.console_main()


def test_line_buffering_handles_modern_and_legacy_streams(monkeypatch):
    modern_calls = []
    legacy_calls = []

    class Modern:
        def reconfigure(self, **kwargs):
            modern_calls.append(kwargs)

    class Legacy:
        def reconfigure(self, **kwargs):
            if "write_through" in kwargs:
                raise TypeError("unsupported")
            legacy_calls.append(kwargs)

    monkeypatch.setattr(sys, "stdout", Modern())
    monkeypatch.setattr(sys, "stderr", Legacy())
    main_mod._line_buffer_standard_streams()
    assert modern_calls == [{"line_buffering": True, "write_through": True}]
    assert legacy_calls == [{"line_buffering": True}]


def test_resource_installer_adapter_loads_and_runs_script(tmp_path, monkeypatch):
    installer = tmp_path / "installer.py"
    installer.write_text("def main(argv=None):\n    return len(argv or [])\n", encoding="utf-8")
    module = resource_install._load_installer(installer)
    assert module.main(["a", "b"]) == 2

    with pytest.raises(RuntimeError, match="was not found"):
        resource_install._load_installer(tmp_path / "missing.py")

    monkeypatch.setattr(resource_install.importlib.util, "spec_from_file_location", lambda *args: None)
    with pytest.raises(RuntimeError, match="Could not load"):
        resource_install._load_installer(installer)

    monkeypatch.setattr(resource_install, "_load_installer", lambda: SimpleNamespace(main=lambda argv: 5))
    assert resource_install.run_resource_installer(["--help"]) == 5


def test_native_resource_defaults_are_portable():
    root = paths.runtime_root()
    for filename in ("env.sh", "cnag-hpc-env.sh"):
        stack_env_files = [
            root / "workflows" / "bash" / stack / filename
            for stack in ("gatk-3.5", "gatk-4.6")
        ]
        assert len({env_file.read_bytes() for env_file in stack_env_files}) == 1

    env_files = [
        root / "workflows" / "bash" / "gatk-3.5" / "env.sh",
        root / "workflows" / "bash" / "gatk-4.6" / "env.sh",
        root / "workflows" / "snakemake" / "gatk-4.6" / "env.sh",
    ]
    config_files = [
        root / "workflows" / backend / "gatk-4.6" / "config.yaml"
        for backend in ("snakemake", "nextflow", "cromwell")
    ]
    assert len({config_file.read_bytes() for config_file in config_files}) == 1

    for env_file in env_files:
        text = env_file.read_text(encoding="utf-8")
        assert 'DATADIR="${CBICALL_DATA:-/cbicall-data}"' in text
        assert "/media/mrueda" not in text

    for config_file in config_files:
        config = yaml.safe_load(config_file.read_text(encoding="utf-8"))
        assert config["datadir"] == "/cbicall-data"


def test_demo_assets_are_part_of_the_python_package():
    assert (demo.ASSET_DIR / "wes" / "run-report.json").is_file()
    assert (
        demo.ASSET_DIR
        / "mtdna"
        / "01_mtoolbox"
        / "mit_prioritized_variants.txt"
    ).is_file()


def test_user_visible_release_metadata_is_consistent():
    root = paths.runtime_root()
    readme = (root / "README.md").read_text(encoding="utf-8")
    report = json.loads((demo.ASSET_DIR / "wes" / "run-report.json").read_text(encoding="utf-8"))

    assert "img.shields.io/pypi/v/cbicall.svg" in readme
    assert report["framework"]["version"] == __version__


def test_release_workflows_enforce_tag_only_policy():
    root = paths.runtime_root()
    workflows = root / ".github" / "workflows"
    stable = (workflows / "publish-pypi.yml").read_text(encoding="utf-8")
    test = (workflows / "publish-testpypi.yml").read_text(encoding="utf-8")
    docker = (workflows / "docker-build-multi-arch.yml").read_text(encoding="utf-8")
    releasing = (root / "RELEASING.md").read_text(encoding="utf-8")

    assert "\n  push:" not in stable
    assert "workflow_dispatch:" in stable
    assert "required: true" in stable
    assert "\n  release:" not in stable
    assert "RELEASE_TAG: ${{ inputs.tag }}" in stable
    assert "ref: refs/tags/${{ inputs.tag }}" in stable
    assert "refs/tags/$RELEASE_TAG" in stable
    assert "Release tag $RELEASE_TAG must be annotated" in stable
    assert "name: pypi" in stable
    assert "python -m build" in stable
    assert "python -m twine check dist/*" in stable

    assert "workflow_dispatch:" in test
    assert 'test "$GITHUB_REF" = "refs/heads/main"' in test
    assert "TestPyPI version must be a prerelease" in test
    assert "name: testpypi" in test
    assert "https://test.pypi.org/legacy/" in test

    assert "tag:" in docker
    assert "ref: refs/tags/${{ inputs.tag }}" in docker
    assert "refs/tags/$RELEASE_TAG" in docker
    assert "Docker release tag $RELEASE_TAG must be annotated" in docker
    assert "setup-qemu-action" not in docker
    assert "runner: ubuntu-24.04-arm" in docker
    assert "runner: ubuntu-24.04\n" in docker
    assert "runs-on: ${{ matrix.runner }}" in docker
    assert "platforms: linux/${{ matrix.arch }}" in docker
    assert "needs: [release, build]" in docker
    assert "push-by-digest=true" in docker
    assert 'docker run --rm "$IMAGE@$DIGEST" cbicall --version' in docker
    assert 'imagetools create --tag "$IMAGE:latest" "$IMAGE:$VERSION"' in docker
    assert "Pushing a tag does not publish to PyPI" in releasing
    assert "Git tags are the canonical release records" in releasing
    assert "Never reuse a published version" in releasing


def test_packaged_cohort_sample_map_is_portable():
    sample_map = paths.runtime_root() / "examples" / "input" / "sample_map.tsv"
    text = sample_map.read_text(encoding="utf-8")
    assert "/media/" not in text
    assert "./gvcfs/CNAG99901P.hc.g.vcf.gz" in text


def test_release_workflows_require_manual_tag_and_native_builds():
    workflows = paths.runtime_root() / ".github" / "workflows"
    for filename in ("publish-pypi.yml", "docker-build-multi-arch.yml"):
        workflow = yaml.load((workflows / filename).read_text(), Loader=yaml.BaseLoader)
        assert set(workflow["on"]) == {"workflow_dispatch"}
        tag = workflow["on"]["workflow_dispatch"]["inputs"]["tag"]
        assert tag["required"] == "true"
        assert tag["type"] == "string"
    docker = yaml.safe_load((workflows / "docker-build-multi-arch.yml").read_text())
    jobs = docker["jobs"]
    assert jobs["build"]["strategy"]["matrix"]["include"] == [
        {"arch": "amd64", "runner": "ubuntu-24.04"},
        {"arch": "arm64", "runner": "ubuntu-24.04-arm"},
    ]
    assert jobs["build"]["needs"] == "release"
    assert set(jobs["publish"]["needs"]) == {"release", "build"}
    assert jobs["build"]["runs-on"] == "${{ matrix.runner }}"
    assert docker["concurrency"]["cancel-in-progress"] is False
