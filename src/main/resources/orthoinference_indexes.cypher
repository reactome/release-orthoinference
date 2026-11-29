// Indexes to speed up orthoinference against the curator-tool-ws Neo4j graph.
// Every statement is idempotent (IF NOT EXISTS), so the file can be re-run safely, e.g.:
//   cypher-shell -u neo4j -p <password> -f src/main/resources/orthoinference_indexes.cypher
// Then wait for the indexes to come online before starting orthoinference:
//   CALL db.awaitIndexes(600);
// After the run, rebuild what this file drops with orthoinference_indexes_after_run.cypher.
//
// Why per-class dbId indexes: curator-tool-ws looks up and writes nodes with patterns like
//   MATCH (n:<SchemaClass> {dbId: $dbId})          (storeNodeProperties, relationship MERGEs)
//   MATCH (n:<SchemaClass>) WHERE n.<attr> = $value (matchInstances / defining-attribute checks)
// Neo4j only uses an index whose label appears in the pattern, so the DatabaseObject(dbId)
// index does not help a MATCH on :Complex, :EntityWithAccessionedSequence, etc.

// ---------------------------------------------------------------------------------------------
// Base indexes (the ones curator-tool-ws creates in CypherQueryUtilities.createDbIdIndex)
// ---------------------------------------------------------------------------------------------
// Where a uniqueness constraint on the same label and property exists (see the end of this file),
// its own index already serves dbId lookups and IF NOT EXISTS skips the CREATE INDEX.
CREATE INDEX db_id_index IF NOT EXISTS FOR (n:DatabaseObject) ON (n.dbId);
CREATE LOOKUP INDEX node_label_lookup_index IF NOT EXISTS FOR (n) ON EACH labels(n);
CREATE INDEX databaseobject_schemaclass_index IF NOT EXISTS FOR (n:DatabaseObject) ON (n.schemaClass);

// The TEXT index on displayName serves the curator tool's name searches (CONTAINS, ENDS WITH), which
// orthoinference never makes, and keeping it up to date adds about 5 ms to the commit of every
// instance orthoinference writes. It is dropped for the run (orthoinference also tells curator-tool-ws
// not to create it at start-up) and rebuilt afterwards by orthoinference_indexes_after_run.cypher.
DROP INDEX databaseobject_text_index_displayname IF EXISTS;

// No RANGE index on displayName: Neo4j 4.4 does not use RANGE indexes in query plans (they only
// prepare for 5.x), so an equality lookup on DatabaseObject.displayName scans the label regardless.

// ---------------------------------------------------------------------------------------------
// dbId per schema class that orthoinference reads, matches or creates
// ---------------------------------------------------------------------------------------------
// Events
CREATE INDEX rle_db_id_index IF NOT EXISTS FOR (n:ReactionLikeEvent) ON (n.dbId);
CREATE INDEX reaction_db_id_index IF NOT EXISTS FOR (n:Reaction) ON (n.dbId);
CREATE INDEX blackboxevent_db_id_index IF NOT EXISTS FOR (n:BlackBoxEvent) ON (n.dbId);
CREATE INDEX polymerisation_db_id_index IF NOT EXISTS FOR (n:Polymerisation) ON (n.dbId);
CREATE INDEX depolymerisation_db_id_index IF NOT EXISTS FOR (n:Depolymerisation) ON (n.dbId);
CREATE INDEX failedreaction_db_id_index IF NOT EXISTS FOR (n:FailedReaction) ON (n.dbId);
CREATE INDEX pathway_db_id_index IF NOT EXISTS FOR (n:Pathway) ON (n.dbId);
CREATE INDEX event_db_id_index IF NOT EXISTS FOR (n:Event) ON (n.dbId);

// Physical entities
CREATE INDEX physicalentity_db_id_index IF NOT EXISTS FOR (n:PhysicalEntity) ON (n.dbId);
CREATE INDEX ewas_db_id_index IF NOT EXISTS FOR (n:EntityWithAccessionedSequence) ON (n.dbId);
CREATE INDEX gee_db_id_index IF NOT EXISTS FOR (n:GenomeEncodedEntity) ON (n.dbId);
CREATE INDEX complex_db_id_index IF NOT EXISTS FOR (n:Complex) ON (n.dbId);
CREATE INDEX entityset_db_id_index IF NOT EXISTS FOR (n:EntitySet) ON (n.dbId);
CREATE INDEX definedset_db_id_index IF NOT EXISTS FOR (n:DefinedSet) ON (n.dbId);
CREATE INDEX candidateset_db_id_index IF NOT EXISTS FOR (n:CandidateSet) ON (n.dbId);
CREATE INDEX polymer_db_id_index IF NOT EXISTS FOR (n:Polymer) ON (n.dbId);
CREATE INDEX simpleentity_db_id_index IF NOT EXISTS FOR (n:SimpleEntity) ON (n.dbId);
CREATE INDEX otherentity_db_id_index IF NOT EXISTS FOR (n:OtherEntity) ON (n.dbId);

// Reference entities
CREATE INDEX referenceentity_db_id_index IF NOT EXISTS FOR (n:ReferenceEntity) ON (n.dbId);
CREATE INDEX rgp_db_id_index IF NOT EXISTS FOR (n:ReferenceGeneProduct) ON (n.dbId);
CREATE INDEX referenceisoform_db_id_index IF NOT EXISTS FOR (n:ReferenceIsoform) ON (n.dbId);
CREATE INDEX referencednasequence_db_id_index IF NOT EXISTS FOR (n:ReferenceDNASequence) ON (n.dbId);
CREATE INDEX referencedatabase_db_id_index IF NOT EXISTS FOR (n:ReferenceDatabase) ON (n.dbId);

// Catalysis and regulation
CREATE INDEX catalystactivity_db_id_index IF NOT EXISTS FOR (n:CatalystActivity) ON (n.dbId);
CREATE INDEX regulation_db_id_index IF NOT EXISTS FOR (n:Regulation) ON (n.dbId);
CREATE INDEX positiveregulation_db_id_index IF NOT EXISTS FOR (n:PositiveRegulation) ON (n.dbId);
CREATE INDEX negativeregulation_db_id_index IF NOT EXISTS FOR (n:NegativeRegulation) ON (n.dbId);
CREATE INDEX requirement_db_id_index IF NOT EXISTS FOR (n:Requirement) ON (n.dbId);
CREATE INDEX posgeneexpreg_db_id_index IF NOT EXISTS FOR (n:PositiveGeneExpressionRegulation) ON (n.dbId);
CREATE INDEX neggeneexpreg_db_id_index IF NOT EXISTS FOR (n:NegativeGeneExpressionRegulation) ON (n.dbId);

// Modified residues (inferred EWAS carry their hasModifiedResidue over)
CREATE INDEX abstractmodifiedresidue_db_id_index IF NOT EXISTS FOR (n:AbstractModifiedResidue) ON (n.dbId);
CREATE INDEX translationalmodification_db_id_index IF NOT EXISTS FOR (n:TranslationalModification) ON (n.dbId);
CREATE INDEX modifiedresidue_db_id_index IF NOT EXISTS FOR (n:ModifiedResidue) ON (n.dbId);
CREATE INDEX groupmodifiedresidue_db_id_index IF NOT EXISTS FOR (n:GroupModifiedResidue) ON (n.dbId);
CREATE INDEX crosslinkedresidue_db_id_index IF NOT EXISTS FOR (n:CrosslinkedResidue) ON (n.dbId);
CREATE INDEX interchaincrosslinkedresidue_db_id_index IF NOT EXISTS FOR (n:InterChainCrosslinkedResidue) ON (n.dbId);
CREATE INDEX intrachaincrosslinkedresidue_db_id_index IF NOT EXISTS FOR (n:IntraChainCrosslinkedResidue) ON (n.dbId);
CREATE INDEX replacedresidue_db_id_index IF NOT EXISTS FOR (n:ReplacedResidue) ON (n.dbId);
CREATE INDEX fragmentmodification_db_id_index IF NOT EXISTS FOR (n:FragmentModification) ON (n.dbId);
CREATE INDEX fragmentinsertion_db_id_index IF NOT EXISTS FOR (n:FragmentInsertionModification) ON (n.dbId);
CREATE INDEX fragmentdeletion_db_id_index IF NOT EXISTS FOR (n:FragmentDeletionModification) ON (n.dbId);
CREATE INDEX fragmentreplaced_db_id_index IF NOT EXISTS FOR (n:FragmentReplacedModification) ON (n.dbId);

// Bookkeeping and shared reference instances
CREATE INDEX stableidentifier_db_id_index IF NOT EXISTS FOR (n:StableIdentifier) ON (n.dbId);
CREATE INDEX instanceedit_db_id_index IF NOT EXISTS FOR (n:InstanceEdit) ON (n.dbId);
CREATE INDEX person_db_id_index IF NOT EXISTS FOR (n:Person) ON (n.dbId);
CREATE INDEX summation_db_id_index IF NOT EXISTS FOR (n:Summation) ON (n.dbId);
CREATE INDEX taxon_db_id_index IF NOT EXISTS FOR (n:Taxon) ON (n.dbId);
CREATE INDEX species_db_id_index IF NOT EXISTS FOR (n:Species) ON (n.dbId);
CREATE INDEX compartment_db_id_index IF NOT EXISTS FOR (n:Compartment) ON (n.dbId);
CREATE INDEX databaseidentifier_db_id_index IF NOT EXISTS FOR (n:DatabaseIdentifier) ON (n.dbId);

// ---------------------------------------------------------------------------------------------
// Property indexes for defining-attribute matching (matchInstances: n.<attr> = $value)
// ---------------------------------------------------------------------------------------------
// Inferred EWAS reference entities are matched/created by UniProt/Ensembl identifier.
CREATE INDEX referenceentity_identifier_index IF NOT EXISTS FOR (n:ReferenceEntity) ON (n.identifier);
CREATE INDEX rgp_identifier_index IF NOT EXISTS FOR (n:ReferenceGeneProduct) ON (n.identifier);
CREATE INDEX referenceisoform_identifier_index IF NOT EXISTS FOR (n:ReferenceIsoform) ON (n.identifier);
CREATE INDEX referencednasequence_identifier_index IF NOT EXISTS FOR (n:ReferenceDNASequence) ON (n.identifier);
CREATE INDEX databaseidentifier_identifier_index IF NOT EXISTS FOR (n:DatabaseIdentifier) ON (n.identifier);

// EWAS coordinates are defining attributes.
CREATE INDEX ewas_coordinates_index IF NOT EXISTS FOR (n:EntityWithAccessionedSequence) ON (n.startCoordinate, n.endCoordinate);

// Stable identifiers (R-MMU-..., etc.).
CREATE INDEX stableidentifier_identifier_index IF NOT EXISTS FOR (n:StableIdentifier) ON (n.identifier);

// Display-name lookups on the classes orthoinference resolves by name.
CREATE INDEX species_displayname_index IF NOT EXISTS FOR (n:Species) ON (n.displayName);
CREATE INDEX taxon_displayname_index IF NOT EXISTS FOR (n:Taxon) ON (n.displayName);
CREATE INDEX referencedatabase_displayname_index IF NOT EXISTS FOR (n:ReferenceDatabase) ON (n.displayName);

// ---------------------------------------------------------------------------------------------
// REQUIRED: uniqueness constraint on DatabaseObject.dbId
// ---------------------------------------------------------------------------------------------
// The graph database comes with uniqueness constraints on dbId for DatabaseObject and for
// ReactionLikeEvent, Reaction, Pathway, Event, PhysicalEntity, GenomeEncodedEntity, Complex,
// EntitySet and ReferenceEntity. Each brings its own index, which is why the dbId indexes above for
// those labels are skipped. curator-tool-ws relies on the DatabaseObject one: it creates a new
// instance's node with a plain CREATE (CurationRepository.storeShell) and counts on the constraint to
// reject a dbId that is already taken. Check that it is there with:
//   SHOW CONSTRAINTS YIELD labelsOrTypes, properties, type
//     WHERE labelsOrTypes = ['DatabaseObject'] AND properties = ['dbId'] RETURN type;
// If it is missing (e.g. a database built without it), create it; this fails if duplicate dbIds
// already exist, which can be found with:
//   MATCH (n:DatabaseObject) WITH n.dbId AS id, count(*) AS c WHERE c > 1 RETURN id, c;
//
// DROP INDEX db_id_index IF EXISTS;
// CREATE CONSTRAINT databaseobject_dbid_unique IF NOT EXISTS FOR (n:DatabaseObject) REQUIRE n.dbId IS UNIQUE;
