-- Allergen Gene Tracker schema.
--
-- Written for PostgreSQL (production, Aiven free tier), but kept to a portable subset so the
-- same file also builds the local SQLite dev database (and would still work on MySQL): no
-- SERIAL, AUTO_INCREMENT, ENUM, or engine-specific types.
-- IDs are assigned by the loader (05_dashboard/etl). Statements are split on semicolons,
-- so don't put semicolons inside comments.

CREATE TABLE allergens (
    allergen_id          INTEGER      PRIMARY KEY,
    iuis_name            VARCHAR(64)  NOT NULL UNIQUE,  -- WHO/IUIS name, e.g. 'Gly m 4.0101'
    protein_name         VARCHAR(255),                  -- e.g. 'Oleosin 3'
    source_food          VARCHAR(64),                   -- crop, lowercase, e.g. 'soybean'
    source_species       VARCHAR(255),                  -- e.g. 'Glycine max'
    protein_accession    VARCHAR(32),                   -- NCBI Protein / UniProt, e.g. 'CAA42646.1'
    nucleotide_accession VARCHAR(32),                   -- e.g. 'X60043.1'
    allergen_evidence    VARCHAR(64),                   -- AllergenOnline evidence category
    protein_family       VARCHAR(255),
    family_id            VARCHAR(32),                   -- InterPro or PANTHER ID
    sources              VARCHAR(255),                  -- e.g. 'AllergenOnline, NCBI, InterPro'
    protein_length       INTEGER                        -- residues, used to place variants
);

CREATE TABLE samples (
    sample_id            INTEGER      PRIMARY KEY,
    accession            VARCHAR(32)  NOT NULL UNIQUE,  -- SRA/ENA run or assembly accession
    biosample            VARCHAR(32),                   -- NCBI BioSample, e.g. 'SAMN08051159'
    study_accession      VARCHAR(32),                   -- e.g. NCBI BioProject 'PRJNA419393'
    crop                 VARCHAR(64)  NOT NULL,         -- 'corn', 'wheat', 'rice', ...
    species              VARCHAR(255),
    cultivar             VARCHAR(255),
    submitter            VARCHAR(255),                  -- who sequenced it, per NCBI
    country              VARCHAR(64),
    country_iso3         CHAR(3),                       -- ISO 3166-1 alpha-3, used for maps
    location             VARCHAR(255),                  -- as reported, e.g. 'USA: Georgia'
    origin               VARCHAR(8)   NOT NULL
        CHECK (origin IN ('local', 'imported', 'unknown')),  -- U.S. = local
    seq_type             VARCHAR(8)   NOT NULL CHECK (seq_type IN ('DNA', 'RNA')),
    data_format          VARCHAR(16)  CHECK (data_format IN ('reads', 'assembly')),
    platform             VARCHAR(64),
    collection_year      INTEGER
);

CREATE TABLE hits (
    hit_id               INTEGER      PRIMARY KEY,
    sample_id            INTEGER      NOT NULL REFERENCES samples (sample_id),
    allergen_id          INTEGER      NOT NULL REFERENCES allergens (allergen_id),
    method               VARCHAR(16)  NOT NULL
        CHECK (method IN ('blastn', 'blastx', 'tblastn', 'blastp', 'hmmer')),
    query_id             VARCHAR(255),                  -- contig / transcript / read ID
    pct_identity         DOUBLE PRECISION,              -- NULL for HMMER
    coverage             DOUBLE PRECISION,              -- % of reference allergen covered
    alignment_length     INTEGER,
    evalue               DOUBLE PRECISION NOT NULL,
    bitscore             DOUBLE PRECISION,
    passes_threshold     BOOLEAN      NOT NULL,         -- per thresholds documented in 03_screening
    review_flags         VARCHAR(255),                  -- e.g. 'VERIFY_ALLERGEN_STATUS', '' if none
    sequence_hash        CHAR(32)                       -- MD5 of the matched protein sequence
);

CREATE TABLE variants (
    variant_id           INTEGER      PRIMARY KEY,
    hit_id               INTEGER      NOT NULL REFERENCES hits (hit_id),
    ref_position         INTEGER      NOT NULL,         -- 1-based position on the reference protein
                                                        -- (insertions go after it, 0 = before 1)
    ref_residue          VARCHAR(1000),                -- '' for insertions
    alt_residue          VARCHAR(1000),                -- '' for deletions
    variant_type         VARCHAR(16)  NOT NULL
        CHECK (variant_type IN ('substitution', 'insertion', 'deletion'))
);

CREATE INDEX idx_hits_sample ON hits (sample_id);
CREATE INDEX idx_hits_allergen ON hits (allergen_id);
CREATE INDEX idx_variants_hit ON variants (hit_id);

-- Denormalized views the dashboard reads from.
CREATE VIEW v_hits AS
SELECT
    h.hit_id, h.method, h.query_id, h.pct_identity, h.coverage, h.alignment_length,
    h.evalue, h.bitscore, h.passes_threshold, h.review_flags,
    s.sample_id, s.accession, s.biosample, s.crop, s.country, s.country_iso3, s.origin,
    s.seq_type,
    a.allergen_id, a.iuis_name, a.protein_name, a.protein_family, a.source_food,
    -- New columns go last, so Postgres can update the view in place (CREATE OR REPLACE)
    -- without dropping it and losing the read-only user's access.
    h.sequence_hash
FROM hits h
JOIN samples s ON s.sample_id = h.sample_id
JOIN allergens a ON a.allergen_id = h.allergen_id;

CREATE VIEW v_variants AS
SELECT
    v.variant_id, v.ref_position, v.ref_residue, v.alt_residue, v.variant_type,
    h.hit_id, h.pct_identity,
    s.sample_id, s.accession, s.crop, s.country, s.origin,
    a.allergen_id, a.iuis_name, a.protein_length
FROM variants v
JOIN hits h ON h.hit_id = v.hit_id
JOIN samples s ON s.sample_id = h.sample_id
JOIN allergens a ON a.allergen_id = h.allergen_id;
