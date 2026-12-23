# Compute options for the simulation campaign

This note records where the campaign can run. It was compiled on 2026-11-21 from the official pages linked below. Prices and deadlines change, so check them again before acting. No route has been chosen yet.

## What the campaign needs

- Thousands of independent serial jobs. Each ligament is one single-core job of 1 to 10 minutes. There is no MPI and no GPU.
- About 3,300 core-hours at refinement level 10, or about 18,000 at level 11, measured on an Apple M2 performance core. The convergence study decides the level.
- A typical HPC or cloud core is slower than an M2 performance core. The factor is not measured; 1.5 to 2 is the planning figure. That gives roughly 6,000 to 7,000 core-hours at level 10 and 30,000 to 40,000 at level 11.
- A request of 50,000 core-hours therefore covers both cases. A short timing test on the chosen machine replaces the planning figure with a measured one.

## Routes that are open

### 1. MeSU, the Sorbonne Université cluster (run by SACADO)

- **Who can have an account**: Sorbonne research staff and graduate students, research staff of other universities and public institutes, and researchers sponsored by a faculty member. The form is signed by the applicant and a lab director.
- **Cost**: 30,000 free core-hours per year for each Sorbonne member. Beyond that, 0.002 euro per core-hour for Sorbonne affiliates and 0.01 euro for other public research structures.
- **Time**: applications are accepted at any time and processed within 48 hours. An account lasts one year.
- **Open point**: whether a former lab member without a contract counts as sponsored. Ask mesu@sorbonne-universite.fr.
- **Source**: https://sacado.sorbonne-universite.fr/account-creation/

### 2. AWS spot instances

- **What it is**: rented Linux machines sold at a discount from spare capacity. It is not an HPC system: there is no scheduler, no shared file system and no support. Amazon can reclaim a machine with two minutes' notice, which loses only the ligaments running at that moment.
- **Who can use it**: anyone with an account. New accounts have a low quota of spot cores and must request an increase.
- **Size**: 64 physical cores (c7g.16xlarge, Arm) or 96 (c7a.24xlarge, AMD) per machine. One 64-core machine delivers about 1,500 core-hours per day.
- **Cost on 2026-11-21, Stockholm region, before VAT**: about 0.0035 euro per core-hour on c7g and 0.0053 on c7a, so about 180 to 270 euros for 50,000 core-hours.
- **Data**: nothing is backed up. The disk is lost when the machine is reclaimed, so results are copied out after each batch (see below).

### 3. GENCI "accès dynamique" through eDARI

- **Who can lead a project**: a member of a French research unit. Users need a formal status in the lab, validation by the lab head and its security officer, and connections from a French institutional network address.
- **Size and time**: requests up to 500,000 core-hours, open all year, decided in a few days to two weeks.
- **Source**: https://www.edari.fr/

### 4. EGI Access Call

- **Who can apply**: the call names individual researchers. It is open continuously and answers within about three weeks.
- **Open point**: whether it suits a request of this size was not confirmed.
- **Source**: https://www.egi.eu/egi-access-call

## Routes that need an institutional position

Each of these requires the project leader to be employed by, or logged in through, an institution.

- EuroHPC Joint Undertaking, all access modes: the leader must hold an employment contract with an organisation in the EU or an associated country. Benchmark and Development Access have a cut-off on the 1st of each month.
- GENCI as project leader, and MesoNET as project leader.
- EOSC EU Node credits, NSF ACCESS and OSPool.
- Research credit programmes of Google Cloud, AWS and Microsoft Azure.

## Paying for a dedicated server

This is the more expensive way to pay. On 2026-11-21 a 96-core OVHcloud server cost about 810 euros per month, and a 48-core Hetzner server about 1,235 euros for 50,000 core-hours including its setup fee.

## Data handling on any machine

Cluster scratch space and cloud disks are working storage, not backups. On every machine the same rule applies as on the development Mac: after each batch of ligaments, `rclone` copies the output to the project's Google Drive folder, and a local file counts as safe only after its checksum matches the copy. Every ligament is defined by a small file of initial coefficients, so a lost run can be rerun exactly.
