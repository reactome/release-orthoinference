// Indexes to rebuild once orthoinference has finished, for the curator tool's use of the graph.
// orthoinference_indexes.cypher drops them before the run because keeping them up to date slows
// down every commit orthoinference makes. The statements are idempotent (IF NOT EXISTS), e.g.:
//   cypher-shell -u neo4j -p <password> -f src/main/resources/orthoinference_indexes_after_run.cypher
// Then wait for the indexes to come online (building the TEXT index takes a few minutes):
//   CALL db.awaitIndexes(1800);
//
// curator-tool-ws also creates the TEXT index the next time it starts on its own (not from
// orthoinference), so a run that stops early does not leave it missing for good.

// Name searches in the curator tool (CONTAINS, ENDS WITH).
CREATE TEXT INDEX databaseobject_text_index_displayname IF NOT EXISTS FOR (n:DatabaseObject) ON (n.displayName);
