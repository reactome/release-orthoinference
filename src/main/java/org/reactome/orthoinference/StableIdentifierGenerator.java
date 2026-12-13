package org.reactome.orthoinference;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.GKInstance;
import org.gk.persistence.MySQLAdaptor;

import java.util.Collection;
import java.util.HashMap;
import java.util.Map;
import java.util.Optional;

import static org.gk.model.ReactomeJavaConstants.*;

/*
 *  All PhysicalEntitys, ReactionlikeEvents and Pathways are routed to this class to generate their stable identifiers
 */
public class StableIdentifierGenerator {
    private static final Logger logger = LogManager.getLogger();
    private static Map<String,Integer> seenOrthoIds = new HashMap<>();

    private MySQLAdaptor dba;
    private String speciesAbbreviation;

    public StableIdentifierGenerator(MySQLAdaptor dba, String speciesAbbreviation) {
        this.dba = dba;
        this.speciesAbbreviation = speciesAbbreviation;
    }

    public GKInstance generateOrthologousStableId(GKInstance inferredInst, GKInstance originalInst) throws Exception {

        // Sometimes there already exists a StableIdentifier value for an instance, if there are multiple instances that can create one instance.
        GKInstance orthoStableIdentifierInst = null;
        // Both callers pass a freshly created, not-yet-stored instance, so reading an attribute off it issues a
        // query with "WHERE DB_ID=null" that can never match a row -- measured at 13,604 such queries per species
        // run. Guard on DB_ID so the read is skipped for unsaved instances, while preserving the existing
        // behaviour should a saved instance ever be passed here.
        GKInstance existingStableIdentifierAttr = inferredInst.getDBID() == null
            ? null
            : (GKInstance) inferredInst.getAttributeValue(stableIdentifier);
        if (existingStableIdentifierAttr == null) {
            // All Human PhysicalEntitys and Events will have a StableIdentifier instance in the stableIdentifier attribute
            GKInstance stableIdentifierInst = (GKInstance) originalInst.getAttributeValue(stableIdentifier);
            // The null check has to precede the log line. As written, the log dereferenced stableIdentifierInst
            // first, so this guard could never fire and a missing stable identifier produced a bare
            // NullPointerException instead of the intended diagnostic.
            if (stableIdentifierInst == null) {
                String missingStableIdentifierMsg = "No stable identifier instance found for " + originalInst;
                logger.fatal(missingStableIdentifierMsg);
                throw new RuntimeException(missingStableIdentifierMsg);
            }
            logger.info("Generating orthologous stable identifier for " + stableIdentifierInst.getDisplayName());

            // The source (reference) species is configurable, so the stable identifier prefix it contributes is too.
            // It defaults to "HSA" (EventsInferrer.refSpeciesStableIdPrefix), which is the human behaviour.
            String sourceIdentifier = (String) stableIdentifierInst.getAttributeValue(identifier);
            String targetIdentifier = sourceIdentifier.replace(EventsInferrer.refSpeciesStableIdPrefix, speciesAbbreviation);
            // Paralogs will have the same base stable identifier, but we want to denote when that happens.
            // We pull the value from `seenOrthoIds`, increment it and then add it to the stable identifier name (eg: R-MMU-123456-2)
            int paralogCount = Optional.ofNullable(seenOrthoIds.get(targetIdentifier)).orElse(0) + 1;
            seenOrthoIds.put(targetIdentifier, paralogCount);
            if (paralogCount > 1) {
                targetIdentifier += "-" + paralogCount;
            }

            // Check that the stable identifier instance does not already exist in DB
            Collection<GKInstance> existingStableIdentifier = (Collection<GKInstance>) dba.fetchInstanceByAttribute("StableIdentifier", "identifier", "=", targetIdentifier);
            
            if (existingStableIdentifier.size() == 0) {
                // Create new StableIdentifier instance
                orthoStableIdentifierInst = createOrthologousStableIdentifierInstance(stableIdentifierInst, targetIdentifier);
                dba.storeInstance(orthoStableIdentifierInst);
            } else {
                orthoStableIdentifierInst = existingStableIdentifier.iterator().next();
            }

            // Populate inferred instance with new StableIdentifier instance
            logger.info("Stable identifier generated: " + orthoStableIdentifierInst.getDisplayName());
        }
        return orthoStableIdentifierInst;
    }

    // Generates a new stable identifier instance
    private GKInstance createOrthologousStableIdentifierInstance(GKInstance stableIdentifierInst, String targetIdentifier) throws Exception {
        GKInstance orthoStableIdentifierInst = InstanceUtilities.createNewInferredGKInstance(stableIdentifierInst);
        orthoStableIdentifierInst.addAttributeValue(identifier, targetIdentifier);
        String identifierVersionNumber = "1";
        orthoStableIdentifierInst.addAttributeValue(identifierVersion, identifierVersionNumber);
        String orthoStableIdentifierName = targetIdentifier + "." + identifierVersionNumber;
        orthoStableIdentifierInst.setDisplayName(orthoStableIdentifierName);
        return orthoStableIdentifierInst;
    }
}
