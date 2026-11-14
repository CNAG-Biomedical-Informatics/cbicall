# Releasing CBIcall

Git tags are the canonical release records. Stable publication does not require
a GitHub Release object.

## Stable release

1. Set the canonical Python version and add its dated `CHANGELOG.md` entry.
2. Run the local release tests, then commit and push `main`.
3. Manually run **Build and test** on `main` and wait for all jobs to pass.
4. Create and push an annotated tag at that tested commit:

   ```bash
   git tag -a vX.Y.Z -m "Tagging version X.Y.Z" <commit>
   git push origin vX.Y.Z
   ```

5. Manually run **Docker build** with `vX.Y.Z` as its tag input. It builds on
   native AMD64 and ARM64 runners (no QEMU), tests each image, then publishes
   the version and `latest` tags. Wait for success.
6. Manually run **Publish to PyPI** (`publish-pypi.yml`) with the same
   `vX.Y.Z` tag and confirm success. Pushing a tag does not publish to PyPI.

The production workflow accepts only annotated stable tags whose `vX.Y.Z`
value matches the Python package version and `CHANGELOG.md` entry. Both manual
workflows require the release tag input, for example `v1.3.1`. PyPI Trusted
Publishing must authorize `publish-pypi.yml` with the `pypi` environment.

Never reuse a published version, move a published tag, or delete a tag when
removing a GitHub Release object.

## TestPyPI prerelease

Set a prerelease Python version and manually dispatch `publish-testpypi.yml`
from `main`. TestPyPI publication does not create or require a Git tag.
