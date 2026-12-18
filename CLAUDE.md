# Project rules

## Memory budget
- Never load large data into RAM. Budgets, summed over all parallel workers: the **API container under 4.5 GB** in total (both gunicorn workers, `/dev/shm`, child processes); **any job step** (sync step, build, harvest, script) **under about 2 GB**.
- If a design needs more, choose another strategy instead: streaming with cursors and generators, SQLite scratch tables, external merge sort, smaller batches, fewer workers.
- No `fetchall()` or full in-memory sets/lists over shard-sized or corpus-sized data. Verification code follows the same rule.
- Scratch and temp files go on the NFS work area, never on local disk.
- Measurement scripts report peak RSS; document the expected peak of any new build step.

Why: the host has 11.4 GB of RAM shared with mongod, celery and gunicorn, and swap has been full (2026-12: the other containers use about 3 GB and swap is mostly free, so the API cap went from 3 GB to 4.5 GB; the sync container stays at 2 GB). A sidecar run that loaded whole shards was killed for lack of memory.
